#!/usr/bin/env python3

import argparse
import itertools
import math
from typing import Iterable, List, Sequence, Tuple

import ROOT


def axis_edges(hist) -> List[float]:
    axis = hist.GetXaxis()
    edges = [axis.GetBinLowEdge(1)]
    for ib in range(1, hist.GetNbinsX() + 1):
        edges.append(axis.GetBinUpEdge(ib))
    return edges


def contiguous_groups(old_edges: Sequence[float], new_edges: Sequence[float]) -> List[List[int]]:
    groups: List[List[int]] = []
    for low, high in zip(new_edges[:-1], new_edges[1:]):
        group = []
        for ib in range(len(old_edges) - 1):
            if old_edges[ib] >= low and old_edges[ib + 1] <= high:
                group.append(ib + 1)
        if not group:
            raise ValueError(f"New bin [{low}, {high}) is not a contiguous merge of the source bins")
        groups.append(group)
    return groups


def parse_edges(spec: str) -> List[float]:
    return [float(token.strip()) for token in spec.split(",") if token.strip()]


def bin_stats(total_hist, matched_hist, half_a_hist, half_b_hist, edges: Sequence[float]) -> List[dict]:
    source_edges = axis_edges(total_hist)
    groups = contiguous_groups(source_edges, edges)
    stats = []
    for group, low, high in zip(groups, edges[:-1], edges[1:]):
        total = sum(total_hist.GetBinContent(ib) for ib in group)
        sumw2 = sum(total_hist.GetBinError(ib) ** 2 for ib in group)
        matched = sum(matched_hist.GetBinContent(ib) for ib in group)
        half_a = sum(half_a_hist.GetBinContent(ib) for ib in group)
        half_a_sumw2 = sum(half_a_hist.GetBinError(ib) ** 2 for ib in group)
        half_b = sum(half_b_hist.GetBinContent(ib) for ib in group)
        half_b_sumw2 = sum(half_b_hist.GetBinError(ib) ** 2 for ib in group)
        neff = total * total / sumw2 if sumw2 > 0.0 else 0.0
        half_a_neff = half_a * half_a / half_a_sumw2 if half_a_sumw2 > 0.0 else 0.0
        half_b_neff = half_b * half_b / half_b_sumw2 if half_b_sumw2 > 0.0 else 0.0
        stats.append(
            {
                "low": low,
                "high": high,
                "yield": total,
                "sumw2": sumw2,
                "neff": neff,
                "rel_err": math.sqrt(sumw2) / total if total > 0.0 else 0.0,
                "purity": matched / total if total > 0.0 else 0.0,
                "half_a_neff": half_a_neff,
                "half_b_neff": half_b_neff,
                "split_asym": abs(math.log10((half_a_neff + 1e-12) / (half_b_neff + 1e-12))),
            }
        )
    return stats


def response_diag_stats(response_hist, reco_edges: Sequence[float], truth_edges: Sequence[float]) -> List[dict]:
    reco_source_edges = axis_edges(response_hist)
    truth_axis = response_hist.GetYaxis()
    truth_source_edges = [truth_axis.GetBinLowEdge(1)]
    for ib in range(1, response_hist.GetNbinsY() + 1):
        truth_source_edges.append(truth_axis.GetBinUpEdge(ib))

    reco_groups = contiguous_groups(reco_source_edges, reco_edges)
    truth_groups = contiguous_groups(truth_source_edges, truth_edges)
    reco_by_low = {(reco_edges[i], reco_edges[i + 1]): reco_groups[i] for i in range(len(reco_groups))}
    truth_by_low = {(truth_edges[i], truth_edges[i + 1]): truth_groups[i] for i in range(len(truth_groups))}

    stats = []
    for low, high in zip(reco_edges[:-1], reco_edges[1:]):
        if (low, high) not in truth_by_low:
            continue
        reco_group = reco_by_low[(low, high)]
        truth_group = truth_by_low[(low, high)]
        diag = sum(response_hist.GetBinContent(ix, iy) for ix in reco_group for iy in truth_group)
        row = sum(response_hist.GetBinContent(ix, iy) for ix in reco_group for iy in range(1, response_hist.GetNbinsY() + 1))
        col = sum(response_hist.GetBinContent(ix, iy) for ix in range(1, response_hist.GetNbinsX() + 1) for iy in truth_group)
        stats.append(
            {
                "low": low,
                "high": high,
                "row_frac": diag / row if row > 0.0 else 0.0,
                "col_frac": diag / col if col > 0.0 else 0.0,
            }
        )
    return stats


def contiguous_merge_schemes(edges: Sequence[float], min_bins: int = 4) -> Iterable[List[float]]:
    interior = list(edges[1:-1])
    for keep_mask in itertools.product([False, True], repeat=len(interior)):
        candidate = [edges[0]]
        for keep, edge in zip(keep_mask, interior):
            if keep:
                candidate.append(edge)
        candidate.append(edges[-1])
        if len(candidate) - 1 >= min_bins:
            yield candidate


def scheme_score(stats: Sequence[dict]) -> Tuple[float, float, float]:
    max_rel = max(item["rel_err"] for item in stats)
    max_split_asym = max(item["split_asym"] for item in stats)
    jaggedness = max(abs(stats[i]["rel_err"] - stats[i - 1]["rel_err"]) for i in range(1, len(stats))) if len(stats) > 1 else 0.0
    return (max_rel + jaggedness, max_split_asym, -min(item["purity"] for item in stats))


def print_bin_table(label: str, stats: Sequence[dict]) -> None:
    print(label)
    for item in stats:
        print(
            f"  [{item['low']:g},{item['high']:g})"
            f" neff={item['neff']:.1f}"
            f" rel={item['rel_err']:.4f}"
            f" purity={item['purity']:.3f}"
            f" split_asym={item['split_asym']:.3f}"
            f" half_neff=({item['half_a_neff']:.1f},{item['half_b_neff']:.1f})"
        )


def print_response_table(label: str, stats: Sequence[dict]) -> None:
    print(label)
    for item in stats:
        print(
            f"  [{item['low']:g},{item['high']:g})"
            f" row_frac={item['row_frac']:.3f}"
            f" col_frac={item['col_frac']:.3f}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate reco/truth binning from unfolding output histograms.")
    parser.add_argument("--input", default="Unfolding/unfolding_output_pp.root")
    parser.add_argument("--reco-edges", default="16,25,30,40,60")
    parser.add_argument("--truth-edges", default="10,13,16,25,30,40,60,70")
    parser.add_argument("--scan", action="store_true", help="Scan all contiguous reco-bin merge schemes built from the file binning.")
    args = parser.parse_args()

    ROOT.gROOT.SetBatch(True)
    root_file = ROOT.TFile.Open(args.input)
    if not root_file or root_file.IsZombie():
        raise SystemExit(f"Failed to open {args.input}")

    h_reco_total = root_file.Get("h_reco_total")
    h_reco_matched = root_file.Get("h_reco_matched")
    h_reco_total_half_response = root_file.Get("h_reco_total_half_response")
    h_reco_total_half_test = root_file.Get("h_reco_total_half_test")
    h_response = root_file.Get("h_response")
    if not all([h_reco_total, h_reco_matched, h_reco_total_half_response, h_reco_total_half_test, h_response]):
        raise SystemExit("Missing required histograms in the input file")

    reco_edges = parse_edges(args.reco_edges)
    truth_edges = parse_edges(args.truth_edges)
    current_reco_edges = axis_edges(h_reco_total)

    if args.scan:
        print("SCAN RESULTS")
        ranked = []
        for candidate in contiguous_merge_schemes(current_reco_edges):
            stats = bin_stats(h_reco_total, h_reco_matched, h_reco_total_half_response, h_reco_total_half_test, candidate)
            ranked.append((scheme_score(stats), candidate, stats))
        ranked.sort(key=lambda item: item[0])
        for _, candidate, stats in ranked[:10]:
            print(f"  edges={','.join(f'{edge:g}' for edge in candidate)} score={scheme_score(stats)}")
        print()

    current_stats = bin_stats(h_reco_total, h_reco_matched, h_reco_total_half_response, h_reco_total_half_test, current_reco_edges)
    proposed_stats = bin_stats(h_reco_total, h_reco_matched, h_reco_total_half_response, h_reco_total_half_test, reco_edges)
    print_bin_table("CURRENT BINNING", current_stats)
    print()
    print_bin_table("PROPOSED BINNING", proposed_stats)
    print()
    print_response_table("PROPOSED RESPONSE DIAGONAL", response_diag_stats(h_response, reco_edges, truth_edges))


if __name__ == "__main__":
    main()
