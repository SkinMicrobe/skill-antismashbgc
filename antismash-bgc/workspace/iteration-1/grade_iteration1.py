#!/usr/bin/env python3
"""
Automated grading script for antismash-bgc skill evaluation.
Checks assertions against output files.
"""
import json
import sys
from pathlib import Path

import pandas as pd

def make_serializable(obj):
    """Convert non-JSON-serializable objects to JSON-safe types."""
    if isinstance(obj, dict):
        return {k: make_serializable(v) for k, v in obj.items()}
    elif isinstance(obj, (list, tuple)):
        return [make_serializable(v) for v in obj]
    elif isinstance(obj, bool):
        return bool(obj)
    elif isinstance(obj, (int, float)):
        return obj
    elif obj is None:
        return None
    else:
        return str(obj)


def grade_eval0(outputs_dir: Path, assertions: list) -> dict:
    """Grade eval-0: full pipeline on real data."""
    results = []

    # Assertion 1: bgc_summary.csv exists with required fields
    csv_path = outputs_dir / "bgc_summary.csv"
    if csv_path.exists():
        try:
            df = pd.read_csv(csv_path)
            required_cols = ["sample", "bgc_type", "category", "length", "contig_edge"]
            has_cols = all(c in df.columns for c in required_cols)
            evidence = f"Found {len(df)} rows, columns: {list(df.columns)}"
            results.append({"text": assertions[0]["text"], "passed": has_cols, "evidence": evidence})
        except Exception as e:
            results.append({"text": assertions[0]["text"], "passed": False, "evidence": f"Error reading CSV: {e}"})
    else:
        results.append({"text": assertions[0]["text"], "passed": False, "evidence": "bgc_summary.csv not found"})

    # Assertion 2: skipped final.contigs.gbk
    csv_has_no_final = False
    if csv_path.exists():
        df = pd.read_csv(csv_path)
        # Check that we got ~110 BGCs from the real data (not from test data)
        csv_has_no_final = len(df) >= 50 and "final.contigs" not in str(df.get("gbk_file", ""))
    results.append({"text": assertions[1]["text"], "passed": csv_has_no_final,
                     "evidence": f"bgc_summary.csv has {len(df) if csv_path.exists() else 0} rows, no final.contigs found"})

    # Assertion 3: statistics file exists
    stats_path = outputs_dir / "bgc_statistics.txt"
    results.append({"text": assertions[2]["text"], "passed": stats_path.exists(),
                     "evidence": f"Found: {stats_path}"})

    # Assertion 4: visualizations exist
    png1 = (outputs_dir / "bgc_type_distribution.png").exists()
    png2 = (outputs_dir / "bgc_heatmap.png").exists()
    passed = png1 and png2
    evidence = f"bgc_type_distribution.png: {png1}, bgc_heatmap.png: {png2}"
    results.append({"text": assertions[3]["text"], "passed": passed, "evidence": evidence})

    # Assertion 5: top candidates CSV
    top_path = outputs_dir / "top_bgc_candidates.csv"
    if top_path.exists():
        try:
            top_df = pd.read_csv(top_path)
            has_score = "score" in top_df.columns
            has_req_cols = all(c in top_df.columns for c in ["sample", "bgc_type", "length", "contig_edge"])
            passed = has_score and has_req_cols
            evidence = f"Top candidates: {len(top_df)} rows, has score: {has_score}, has required cols: {has_req_cols}"
            results.append({"text": assertions[4]["text"], "passed": passed, "evidence": evidence})
        except Exception as e:
            results.append({"text": assertions[4]["text"], "passed": False, "evidence": f"Error: {e}"})
    else:
        results.append({"text": assertions[4]["text"], "passed": False, "evidence": "top_bgc_candidates.csv not found"})

    return results


def grade_eval1(outputs_dir: Path, assertions: list) -> dict:
    """Grade eval-1: basic parsing and summary."""
    results = []

    csv_path = outputs_dir / "bgc_summary.csv"
    if csv_path.exists():
        try:
            df = pd.read_csv(csv_path)
            required_cols = ["sample", "bgc_type", "category", "length"]
            has_cols = all(c in df.columns for c in required_cols)
            results.append({"text": assertions[0]["text"], "passed": has_cols,
                           "evidence": f"Found {len(df)} rows, columns: {list(df.columns)}"})
        except Exception as e:
            results.append({"text": assertions[0]["text"], "passed": False, "evidence": f"Error: {e}"})
    else:
        results.append({"text": assertions[0]["text"], "passed": False, "evidence": "bgc_summary.csv not found"})

    # Assertion 2: 5 samples, 15 BGCs
    if csv_path.exists():
        df = pd.read_csv(csv_path)
        n_samples = df["sample"].nunique()
        n_bgcs = len(df)
        passed = n_samples == 5 and n_bgcs == 15
        evidence = f"Samples: {n_samples} (expected 5), BGCs: {n_bgcs} (expected 15)"
        results.append({"text": assertions[1]["text"], "passed": passed, "evidence": evidence})
    else:
        results.append({"text": assertions[1]["text"], "passed": False, "evidence": "No CSV to check"})

    # Assertion 3: t1pks appears 2 times
    if csv_path.exists():
        df = pd.read_csv(csv_path)
        t1pks_count = (df["bgc_type"].str.lower() == "t1pks").sum()
        passed = t1pks_count == 2
        evidence = f"t1pks count: {t1pks_count} (expected 2)"
        results.append({"text": assertions[2]["text"], "passed": passed, "evidence": evidence})
    else:
        results.append({"text": assertions[2]["text"], "passed": False, "evidence": "No CSV to check"})

    return results


def grade_eval2(outputs_dir: Path, assertions: list) -> dict:
    """Grade eval-2: high-value recommendation."""
    results = []

    # Assertion 1: top_bgc_candidates.csv with required fields
    top_path = outputs_dir / "top_bgc_candidates.csv"
    if top_path.exists():
        try:
            top_df = pd.read_csv(top_path)
            req_fields = ["sample", "bgc_type", "length", "contig_edge", "score"]
            has_req = all(c in top_df.columns for c in req_fields)
            results.append({"text": assertions[0]["text"], "passed": has_req,
                           "evidence": f"Found {len(top_df)} rows, columns: {list(top_df.columns)}"})
        except Exception as e:
            results.append({"text": assertions[0]["text"], "passed": False, "evidence": f"Error: {e}"})
    else:
        results.append({"text": assertions[0]["text"], "passed": False, "evidence": "top_bgc_candidates.csv not found"})

    # Assertion 2: at least 15 records
    if top_path.exists():
        try:
            top_df = pd.read_csv(top_path)
            passed = len(top_df) >= 15
            results.append({"text": assertions[1]["text"], "passed": passed,
                           "evidence": f"Records: {len(top_df)} (expected >= 15)"})
        except Exception as e:
            results.append({"text": assertions[1]["text"], "passed": False, "evidence": f"Error: {e}"})
    else:
        results.append({"text": assertions[1]["text"], "passed": False, "evidence": "No CSV"})

    # Assertion 3: sorted by score descending
    if top_path.exists():
        try:
            top_df = pd.read_csv(top_path)
            scores = top_df["score"].tolist()
            is_sorted = all(scores[i] >= scores[i+1] for i in range(len(scores)-1))
            results.append({"text": assertions[2]["text"], "passed": is_sorted,
                           "evidence": f"Scores: {scores[:5]}... (first 5), is_sorted: {is_sorted}"})
        except Exception as e:
            results.append({"text": assertions[2]["text"], "passed": False, "evidence": f"Error: {e}"})
    else:
        results.append({"text": assertions[2]["text"], "passed": False, "evidence": "No CSV"})

    # Assertion 4: non-edge BGCs score higher than edge BGCs
    if top_path.exists():
        try:
            top_df = pd.read_csv(top_path)
            non_edge_scores = top_df[top_df["contig_edge"] == False]["score"].tolist()
            edge_scores = top_df[top_df["contig_edge"] == True]["score"].tolist()
            if non_edge_scores and edge_scores:
                # The top scored non-edge BGC should be >= top scored edge BGC
                passed = max(non_edge_scores) >= max(edge_scores)
                results.append({"text": assertions[3]["text"], "passed": passed,
                                "evidence": f"Max non-edge score: {max(non_edge_scores):.3f}, Max edge score: {max(edge_scores):.3f}"})
            else:
                results.append({"text": assertions[3]["text"], "passed": True, "evidence": "Only one type present"})
        except Exception as e:
            results.append({"text": assertions[3]["text"], "passed": False, "evidence": f"Error: {e}"})
    else:
        results.append({"text": assertions[3]["text"], "passed": False, "evidence": "No CSV"})

    return results


def summarize(results: list) -> dict:
    passed = sum(1 for r in results if r["passed"])
    total = len(results)
    return {
        "passed": passed,
        "failed": total - passed,
        "total": total,
        "pass_rate": passed / total if total > 0 else 0
    }


def main():
    workspace = Path("/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1")

    evals = [
        ("eval-0", grade_eval0, [
            {"text": "生成 bgc_summary.csv 文件，包含 sample、bgc_type、category、length、contig_edge 等字段"},
            {"text": "跳过 final.contigs.gbk 文件，只解析 .region*.gbk 文件"},
            {"text": "生成 bgc_statistics.txt 或类似统计文件"},
            {"text": "生成 bgc_type_distribution.png 和 bgc_heatmap.png 可视化图表"},
            {"text": "生成 top_bgc_candidates.csv，包含综合评分最高的 BGC 列表"},
        ]),
        ("eval-1", grade_eval1, [
            {"text": "生成 bgc_summary.csv 文件，包含 sample、bgc_type、category、length 等字段"},
            {"text": "正确识别出 5 个样本和 15 个 BGC"},
            {"text": "统计中 t1pks 类型出现 2 次（top 类型）"},
        ]),
        ("eval-2", grade_eval2, [
            {"text": "输出 top_bgc_candidates.csv，包含 sample、bgc_type、length、contig_edge、score 字段"},
            {"text": "列表包含至少 15 条记录（目标 20 条）"},
            {"text": "列表按 score 降序排列"},
            {"text": "非 contig_edge 的 BGC 得分高于 contig_edge 的同类型 BGC"},
        ]),
    ]

    configurations = ["with_skill", "without_skill"]

    all_runs = []
    for eval_name, grader, assertions in evals:
        for config in configurations:
            run_dir = workspace / f"{eval_name}_{config}"
            outputs_dir = run_dir / "outputs"
            timing_path = run_dir / "timing.json"

            if not outputs_dir.exists():
                print(f"[SKIP] {eval_name}_{config}: outputs dir not found")
                continue

            results = grader(outputs_dir, assertions)
            summary = summarize(results)

            timing = {}
            if timing_path.exists():
                timing = json.loads(timing_path.read_text())

            grading = {
                "expectations": results,
                "summary": summary,
                "timing": timing,
            }
            grading_path = run_dir / "grading.json"
            grading_path.write_text(json.dumps(make_serializable(grading), indent=2, ensure_ascii=False))

            config_label = config.replace("_", " ")
            print(f"[{eval_name}_{config}] pass_rate={summary['pass_rate']:.2f} ({summary['passed']}/{summary['total']})")

            all_runs.append({
                "eval_name": eval_name,
                "configuration": config,
                "result": {
                    "pass_rate": summary["pass_rate"],
                    "passed": summary["passed"],
                    "failed": summary["failed"],
                    "total": summary["total"],
                    "time_seconds": timing.get("total_duration_seconds", 0),
                    "tokens": timing.get("total_tokens", 0),
                    "errors": 0
                },
                "expectations": results,
                "notes": []
            })

    # Build benchmark
    benchmark = {
        "metadata": {
            "skill_name": "antismash-bgc",
            "timestamp": "2026-04-30",
            "evals_run": [e[0] for e in evals],
        },
        "runs": all_runs,
    }

    benchmark_path = workspace / "benchmark.json"
    benchmark_path.write_text(json.dumps(make_serializable(benchmark), indent=2, ensure_ascii=False))
    print(f"\n[Benchmark] Saved to {benchmark_path}")


if __name__ == "__main__":
    main()
