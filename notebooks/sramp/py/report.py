"""The re-interpretation's results as tables and figures: what sramp wrote, read back.

``sramp_service.run`` publishes ``<out>/results/composition/<sample>/<sample>.*``; these read
every sample's ``inferred_composition.csv`` and ``inference_diagnostics.csv`` into one table
each, and draw them with plotly.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

DIAGNOSTICS = ["sample", "status", "n_reads", "n_genomes", "unexplained_fraction", "observed_unexplained_fraction"]


def _read(out: str, name: str) -> pd.DataFrame:
    frames = [pd.read_csv(p) for p in sorted(Path(out, "results", "composition").glob(f"*/*.{name}"))]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def composition(out: str, names: dict[str, str] | None = None) -> pd.DataFrame:
    """Every sample's inferred composition, a row per sample and genome (or sramp's background
    entry, the reads none of the genomes explain), ``label`` its display name from ``names``."""
    frame = _read(out, "inferred_composition.csv")
    if len(frame):
        background = frame["resolution"].eq("background")
        frame["label"] = frame["genome_id"].map(lambda g: (names or {}).get(g) or g)
        frame.loc[background, "label"] = "Not explained by these genomes"
    return frame


def diagnostics(out: str) -> pd.DataFrame:
    """Each sample's fit: its status, reads, and the fraction the genomes leave unexplained."""
    frame = _read(out, "inference_diagnostics.csv")
    return frame[[c for c in DIAGNOSTICS if c in frame]] if len(frame) else frame


def stacked(frame: pd.DataFrame, value: str = "inferred_mean", title: str = "Inferred composition"):
    """A bar per sample, stacked by genome: ``value`` (inferred_mean, or observed_rel_abundance)."""
    import plotly.express as px

    order = frame.groupby("label")[value].sum().sort_values(ascending=False).index.tolist()
    fig = px.bar(
        frame,
        x="sample",
        y=value,
        color="label",
        category_orders={"label": order},
        hover_data={"inferred_lo": ":.3f", "inferred_hi": ":.3f", "presence_prob": ":.2f"},
        labels={value: "relative abundance", "label": "genome", "sample": "sample"},
        title=title,
    )
    fig.update_layout(barmode="stack", yaxis_range=[0, 1], legend_traceorder="normal")
    return fig


def presence(frame: pd.DataFrame, title: str = "Presence probability"):
    """A heatmap of each genome's presence probability in each sample."""
    import plotly.express as px

    grid = frame[frame["resolution"] != "background"].pivot_table(
        index="label", columns="sample", values="presence_prob"
    )
    fig = px.imshow(grid, zmin=0, zmax=1, color_continuous_scale="Blues", aspect="auto", title=title)
    fig.update_layout(xaxis_title="sample", yaxis_title="genome", coloraxis_colorbar_title="P(present)")
    return fig
