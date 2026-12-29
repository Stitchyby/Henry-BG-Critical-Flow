"""Train the Henry-BG surrogate on six SI inputs and two transformed targets."""

import hashlib
import json
import os
import random
import time
from pathlib import Path

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")

import numpy as np
import pandas as pd
import torch
from scipy.special import logit
from sklearn.preprocessing import StandardScaler
from torch import nn
from torch.utils.data import DataLoader, TensorDataset

ROOT = Path(__file__).resolve().parent
X = ["P0_Pa", "h0_J_kg", "D_m", "L_m", "K_entry", "epsilon_m"]
Y = ["Gc_kg_m2_s", "Pc_Pa"]
COUNTS = {"train": 8400, "validation": 1800, "test": 1800}
CK = ROOT / "Henry_BG_MLP.pt"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read_json(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def save_json(p, d):
    with p.open("x", encoding="utf8") as f:
        json.dump(d, f, indent=2, allow_nan=False, ensure_ascii=False)


def read_split(DATA, k):
    f = pd.read_csv(DATA / f"{k}.csv", low_memory=False)
    assert list(f) == ["proposal_index"] + X + Y and len(f) == COUNTS[k]
    assert f.proposal_index.is_unique and np.isfinite(f.to_numpy()).all()
    assert (f.D_m > 0).all() and (f.P0_Pa > f.Pc_Pa).all() and (f[Y] > 0).all().all()
    return f


def inputs(f):
    return f[X].to_numpy(float)


def transformed_targets(f):
    return np.column_stack(
        (
            np.log(f.Gc_kg_m2_s.to_numpy(float)),
            logit(f.Pc_Pa.to_numpy(float) / f.P0_Pa.to_numpy(float)),
        )
    )


def fit_scalers(f):
    return StandardScaler().fit(inputs(f)), StandardScaler().fit(transformed_targets(f))


def network() -> nn.Sequential:
    model = nn.Sequential(
        nn.Linear(6, 64),
        nn.Tanh(),
        nn.Linear(64, 64),
        nn.Tanh(),
        nn.Linear(64, 2),
    )
    if sum(parameter.numel() for parameter in model.parameters()) != 4_738:
        raise RuntimeError("unexpected parameter count")
    return model


def train(DATA, OUT):
    config = read_json(ROOT / "config.json")
    assert config["internal_features"] == X and config["outputs"] == Y
    OUT.mkdir(parents=True, exist_ok=False)
    checkpoint = OUT / CK.name
    seed = int(config["seed"])
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.benchmark = False
    device = torch.device(
        "cuda" if torch.cuda.is_available() and config.get("use_cuda", True) else "cpu"
    )

    frames = {k: read_split(DATA, k) for k in ("train", "validation")}
    x_scaler, y_scaler = fit_scalers(frames["train"])

    def arrays(frame):
        return (
            x_scaler.transform(inputs(frame)).astype(np.float32),
            y_scaler.transform(transformed_targets(frame)).astype(np.float32),
        )

    x_train, y_train = arrays(frames["train"])
    x_validation, y_validation = arrays(frames["validation"])
    loader = DataLoader(
        TensorDataset(torch.from_numpy(x_train), torch.from_numpy(y_train)),
        batch_size=int(config["batch_size"]),
        shuffle=True,
        generator=torch.Generator().manual_seed(seed),
        pin_memory=device.type == "cuda",
    )
    model = network().to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=float(config["learning_rate"]))
    init_sha = hashlib.sha256(
        b"".join(
            v.detach().cpu().numpy().tobytes() for v in model.state_dict().values()
        )
    ).hexdigest()
    config.update(
        initial_state_tensor_sha256=init_sha,
        actual_optimizer_defaults=optimizer.defaults,
    )
    save_json(OUT / "config.json", config)
    loss_function = nn.MSELoss()
    validation_x = torch.as_tensor(x_validation, device=device)
    validation_y = torch.as_tensor(y_validation, device=device)
    best_loss, best_epoch, best_state, stale = float("inf"), 0, None, 0
    history = []
    started = time.perf_counter()

    for epoch in range(1, int(config["max_epochs"]) + 1):
        model.train()
        error_sum, element_count = 0.0, 0
        for features, targets in loader:
            features = features.to(device, non_blocking=True)
            targets = targets.to(device, non_blocking=True)
            optimizer.zero_grad(set_to_none=True)
            prediction = model(features)
            loss = loss_function(prediction, targets)
            loss.backward()
            optimizer.step()
            error_sum += float(loss.detach()) * targets.numel()
            element_count += targets.numel()
        train_loss = error_sum / element_count
        model.eval()
        with torch.no_grad():
            validation_loss = float(loss_function(model(validation_x), validation_y))
        improved = validation_loss < best_loss
        if improved:
            best_loss, best_epoch, stale = validation_loss, epoch, 0
            best_state = {
                key: value.detach().cpu().clone()
                for key, value in model.state_dict().items()
            }
        else:
            stale += 1
        history.append(
            {
                "epoch": epoch,
                "train_scaled_mse": train_loss,
                "validation_scaled_mse": validation_loss,
                "is_best": improved,
            }
        )
        if epoch == 1 or epoch % 50 == 0:
            print(
                f"epoch={epoch} train={train_loss:.8g} val={validation_loss:.8g} best={best_epoch}",
                flush=True,
            )
        if stale >= int(config["patience"]):
            print(f"early_stop epoch={epoch} best={best_epoch}", flush=True)
            break

    elapsed = time.perf_counter() - started
    if best_state is None:
        raise RuntimeError("training produced no checkpoint")
    model.load_state_dict(best_state)
    model.eval()

    training = {
        "best_epoch": best_epoch,
        "epochs_ran": len(history),
        "best_validation_scaled_mse": best_loss,
        "device": str(device),
        "elapsed_seconds": elapsed,
    }
    scales = {
        "input_scaler_mean": x_scaler.mean_.tolist(),
        "input_scaler_scale": x_scaler.scale_.tolist(),
        "target_scaler_mean": y_scaler.mean_.tolist(),
        "target_scaler_scale": y_scaler.scale_.tolist(),
    }
    ck = dict(
        model_version=config["model_version"],
        model_state_dict=best_state,
        architecture=config["architecture"],
        activation="Tanh",
        parameter_count=4738,
        features=X,
        outputs=Y,
        target_transforms=config["target_transforms"],
        seed=seed,
        training=training,
        **scales,
    )
    with checkpoint.open("xb") as f:
        torch.save(ck, f)
    pd.DataFrame(history).to_csv(OUT / "history.csv", index=False, mode="x")
    save_json(
        OUT / "scalers.json",
        dict(
            features=X, outputs=Y, target_transforms=ck["target_transforms"], **scales
        ),
    )
    save_json(
        OUT / "training.json",
        {"training": training, "checkpoint": CK.name, "sha256": sha(checkpoint)},
    )
    print(training, flush=True)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("splits", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    train(args.splits, args.output)
