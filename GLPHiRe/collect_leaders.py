"""Summarize completed independent searches without changing their outputs."""

import argparse
from pathlib import Path
import re

import pandas as pd

from GLPHiRe_main import read_parameters


def collect(names, root=Path("Data_output")):
    """Return all iteration leaders and one highest-scoring row per sequence."""
    if not names or len(set(names)) != len(names):
        raise ValueError("Provide distinct run names")
    inputs = None
    leaders = []
    for name in names:
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", name):
            raise ValueError(f"Invalid run name {name}")
        folder = root / f"{name}_appendix"
        current = tuple((folder / f).read_bytes() for f in ("parameters.txt", "seeds.csv", "reference.csv"))
        if inputs is not None and inputs != current:
            raise ValueError("Compare runs with identical settings, seeds and reference panel")
        inputs = current
        settings = read_parameters(folder / "parameters.txt")
        summary = pd.read_csv(folder / "iteration_summary.csv", keep_default_na=False)
        if summary.empty or summary.iteration.tolist() != list(range(len(summary))):
            raise ValueError(f"Check the iteration record of {name}")
        if (len(summary) != settings["max_iterations"] and
                summary.accumulated.iloc[-1] < settings["max_peptide_count"]):
            raise ValueError(f"Run {name} has not reached a stopping condition")
        for record in summary.itertuples():
            table = pd.read_csv(folder / f"docking_normalize_{record.iteration}.csv",
                                keep_default_na=False)
            if len(table) != record.prefiltered:
                raise ValueError(f"Inconsistent row count in {name}, iteration {record.iteration}")
            if table.empty:
                continue
            leader = table.iloc[0].to_dict()
            if leader["ID"] != record.leader_id or leader["peptides"] != record.leader_sequence:
                raise ValueError(f"Inconsistent leader in {name}, iteration {record.iteration}")
            leaders.append({"run": name, **leader})
    full = pd.DataFrame(leaders, columns=["run", *table.columns])
    unique = (full.sort_values("average_score", ascending=False, kind="stable")
              .drop_duplicates("peptides").reset_index(drop=True))
    return full, unique


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="+", help="Run names without .csv")
    parser.add_argument("--out", required=True, type=Path, help="New summary folder")
    args = parser.parse_args()
    full, unique = collect(args.names)
    args.out.mkdir(parents=True, exist_ok=False)
    full.to_csv(args.out / "round_leaders.csv", index=False)
    unique.to_csv(args.out / "unique_leaders.csv", index=False)
    eligible = unique.loc[unique["eligible"].eq(True)]
    eligible.to_csv(args.out / "unique_eligible_leaders.csv", index=False)
    print(f"{len(full)} leaders, {len(unique)} distinct sequences, {len(eligible)} eligible")


if __name__ == "__main__":
    main()
