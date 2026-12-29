"""Predict Henry-BG critical mass flux and pressure from six SI inputs."""

import argparse
import os
from pathlib import Path

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")

import numpy as np
import pandas as pd
import torch
from scipy.special import expit

if __package__:
    from .train import CK, X, Y, network
else:
    from train import CK, X, Y, network


def load_model(path=CK, device="cpu"):
    ck = torch.load(path, map_location="cpu", weights_only=True)
    if (
        ck["features"] != X
        or ck["outputs"] != Y
        or ck["target_transforms"] != ["log(Gc)", "logit(Pc/P0)"]
    ):
        raise ValueError("Incompatible checkpoint")
    net = network()
    net.load_state_dict(ck["model_state_dict"], strict=True)
    return net.to(device).eval(), ck


@torch.no_grad()
def predict(frame, net, ck):
    x = frame[X].to_numpy(dtype=float)
    if (
        not len(x)
        or not np.isfinite(x).all()
        or np.any(x[:, :4] <= 0)
        or np.any(x[:, 4:] < 0)
    ):
        raise ValueError(
            "Require positive P0,h0,D,L and nonnegative K_entry,epsilon in SI units"
        )
    xs = (
        (x - np.asarray(ck["input_scaler_mean"])) / np.asarray(ck["input_scaler_scale"])
    ).astype(np.float32)
    device = next(net.parameters()).device
    z = net(torch.as_tensor(xs, device=device)).cpu().numpy()
    # Invert target scaling in float32 before applying the physical transforms.
    y = z.copy()
    y *= np.asarray(ck["target_scaler_scale"])
    y += np.asarray(ck["target_scaler_mean"])
    y = y.astype(float)
    result = np.column_stack(
        [np.exp(np.clip(y[:, 0], -20, 20)), x[:, 0] * expit(y[:, 1])]
    )
    if (
        not np.isfinite(result).all()
        or np.any(result <= 0)
        or np.any(result[:, 1] >= x[:, 0])
    ):
        raise ValueError("Prediction outside physical bounds")
    return result, z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--checkpoint", type=Path, default=CK)
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    args = parser.parse_args()
    frame = pd.read_csv(args.input)
    net, ck = load_model(args.checkpoint, args.device)
    values, _ = predict(frame, net, ck)
    out = frame[[k for k in ["proposal_index"] + X if k in frame]].copy()
    out[["Gc_pred_kg_m2_s", "Pc_pred_Pa"]] = values
    out.to_csv(args.output, index=False, encoding="utf-8-sig", mode="x")


if __name__ == "__main__":
    main()
