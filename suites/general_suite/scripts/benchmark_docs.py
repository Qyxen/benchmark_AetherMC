"""Record benchmark outputs and refresh the generated results section."""

from __future__ import annotations

import json
import os
import platform
import subprocess
from datetime import datetime
from pathlib import Path
from typing import Any

SUITE_ROOT = Path(__file__).resolve().parents[1]
BENCHMARK_ROOT = SUITE_ROOT.parents[1]
RESULTS_FILE = BENCHMARK_ROOT / "docs" / "results" / "latest_benchmarks.json"
DOCS_FILE = BENCHMARK_ROOT / "docs" / "benchmarks.md"
START_MARKER = "<!-- AUTO-GENERATED RESULTS: START -->"
END_MARKER = "<!-- AUTO-GENERATED RESULTS: END -->"


def _revision() -> str:
    aethermc_root = Path(
        os.environ.get("AETHERMC_ROOT", BENCHMARK_ROOT.parent / "AetherMC")
    )
    result = subprocess.run(
        ["git", "-C", str(aethermc_root), "rev-parse", "--short", "HEAD"],
        capture_output=True,
        check=False,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"Unable to resolve the AetherMC revision at {aethermc_root}: {result.stderr.strip()}"
        )
    return result.stdout.strip()


def _fmt(value: Any, precision: int = 2) -> str:
    if value is None:
        return "n/a"
    if isinstance(value, float):
        if value != 0 and abs(value) < 10 ** (-precision):
            return f"{value:.{precision}e}"
        return f"{value:.{precision}f}"
    return str(value)


def _render_raw(payload: dict[str, Any]) -> list[str]:
    lines = [
        "### Raw CAD ray tracing",
        "",
        "| Model | Mode | Rays | 1T finite / INF (ns/ray) | Threads finite / INF (Mray/s) | Build (ms) | Memory (MiB) | Misses |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    mode_names = {
        "faceted": "Faceted (Q8)",
        "asd": "Full (ASD)",
        "xdg": "XDG (Embree 4 + MOAB)",
    }
    for model in payload.get("models", []):
        modes = model.get("modes", {})
        for mode in ("faceted", "asd", "xdg"):
            if mode not in modes:
                continue
            values = modes[mode]
            lines.append(
                f"| {model['name']} ({_fmt(model.get('mfp_cm'))} cm) | {mode_names[mode]} | "
                f"{model.get('rays', 'n/a')} | "
                f"{_fmt(values.get('single_finite_ns'))} / {_fmt(values.get('single_infinite_ns'))} | "
                f"{_fmt(values.get('multi_finite_mrays'))} / {_fmt(values.get('multi_infinite_mrays'))} | "
                f"{_fmt(values.get('build_ms'))} | {_fmt(values.get('memory_mib'))} | "
                f"{values.get('misses', 'n/a')} |"
            )
    return lines


def _render_transport(payload: dict[str, Any]) -> list[str]:
    lines = [
        "### OpenMC transport",
        "",
        "| Case | Engine | Init (s) | Transport (s) | Active rate (p/s) | Speedup vs MOAB / DD | k-effective / tally | Lost particles |",
        "|---|---|---:|---:|---:|---:|---|---:|",
    ]
    for case in payload.get("cases", []):
        engines = case.get("engines", {})
        moab_rate = engines.get("MOAB DAGMC", {}).get("rate_active")
        dd_rate = engines.get("Double-Down", {}).get("rate_active")
        for engine, result in case.get("engines", {}).items():
            physics = "n/a"
            if result.get("keff") is not None:
                physics = f"k={_fmt(result['keff'], 5)} +/- {_fmt(result.get('keff_std'), 5)}"
            elif result.get("tally_mean") is not None:
                physics = f"{_fmt(result['tally_mean'], 5)} +/- {_fmt(result.get('tally_std'), 5)}"
            speedups = "n/a"
            if engine == "AetherMC" and result.get("rate_active"):
                speedups = " / ".join(
                    f"{result['rate_active'] / rate:.2f}x" if rate else "n/a"
                    for rate in (moab_rate, dd_rate)
                )
            lines.append(
                f"| {case['name']} | {engine} | {_fmt(result.get('init_s'))} | "
                f"{_fmt(result.get('transport_s'))} | {_fmt(result.get('rate_active'), 1)} | "
                f"{speedups} | {physics} | {result.get('lost', 'n/a')} |"
            )
    return lines


def _render_tetmesh(payload: dict[str, Any]) -> list[str]:
    lines = [
        "### Unstructured tetrahedral tallies",
        "",
        "| Mesh | Estimator | Engine | Active rate (p/s) | Init (s) | Speedup vs MOAB / XDG (rate; init) | Conservation error | Pearson r vs. AetherMesh |",
        "|---:|---|---|---:|---:|---|---:|---:|",
    ]
    for case in payload.get("cases", []):
        engines = case.get("engines", {})
        moab_rate = engines.get("moab", {}).get("rate")
        xdg_rate = engines.get("xdg", {}).get("rate")
        moab_init = engines.get("moab", {}).get("init_s")
        xdg_init = engines.get("xdg", {}).get("init_s")
        for engine, result in engines.items():
            corr = result.get("pearson_r")
            speedups = "n/a"
            if engine == "aethermc" and result.get("rate"):
                speedups = " / ".join(
                    (
                        f"{result['rate'] / rate:.2f}x; {init / result['init_s']:.2f}x"
                        if rate and init and result.get("init_s")
                        else "n/a"
                    )
                    for rate, init in ((moab_rate, moab_init), (xdg_rate, xdg_init))
                )
            lines.append(
                f"| {case['num_tets']:,} | {case['estimator']} | {engine} | "
                f"{_fmt(result.get('rate'), 1)} | {_fmt(result.get('init_s'))} | {speedups} | "
                f"{_fmt(result.get('conservation_error'), 3)} | {_fmt(corr, 12)} |"
            )
    return lines


def _render_integration(payload: dict[str, Any]) -> list[str]:
    summary = payload.get("summary", {})
    lines = [
        "### STL-to-AMC / analytic CSG integration",
        "",
        f"Integration tests: **{summary.get('passed', 'n/a')} passed**, "
        f"**{summary.get('skipped', 'n/a')} skipped**, **{summary.get('failed', 0)} failed**.",
        "",
    ]
    if payload.get("metrics"):
        lines.extend(["| Check | Measured output |", "|---|---|"])
        for metric in payload["metrics"]:
            lines.append(
                f"| {metric['name']} | `{metric['output'].replace('|', '&#124;')}` |"
            )
        lines.append("")
    return lines


def _render_geometry_verification(payload: dict[str, Any]) -> list[str]:
    output = payload.get("output", "").rstrip()
    lines = [
        "### MOAB / Double-Down geometry verification",
        "",
        f"Configuration: {payload.get('threads', 'n/a')} threads, "
        f"{payload.get('verification_rays', 'n/a'):,} verification rays and "
        f"{payload.get('benchmark_rays', 'n/a'):,} benchmark rays per model.",
        "",
        "The runner stores and publishes the complete measured output, including "
        "per-model correctness checks and timing results:",
        "",
        "```text",
        output,
        "```",
    ]
    return lines


def render_latest_results(data: dict[str, Any]) -> str:
    sections = data.get("sections", {})
    lines = [
        "## Latest automated results",
        "",
        "Generated by the benchmark runners from their latest successful outputs. "
        "Sections update independently when their corresponding runner completes.",
        "",
    ]
    metadata = data.get("metadata", {})
    if metadata:
        lines.extend(
            [
                f"- Last refreshed: {data.get('updated_at', 'unknown')}",
                f"- AetherMC revision: `{metadata.get('aethermc_revision', 'unknown')}`",
                f"- Machine: {metadata.get('machine', 'unknown')}",
                "",
            ]
        )
    renderers = {
        "raw_ray_tracing": _render_raw,
        "openmc_transport": _render_transport,
        "tetmesh": _render_tetmesh,
        "integration": _render_integration,
        "geometry_verification": _render_geometry_verification,
    }
    for key, renderer in renderers.items():
        entry = sections.get(key)
        if not entry:
            continue
        lines.extend([f"_Updated: {entry.get('updated_at', 'unknown')}_", ""])
        section_data = entry.get("data", {})
        if section_data.get("threads") is not None:
            lines.extend([f"Configuration: {section_data['threads']} threads.", ""])
        lines.extend(renderer(section_data))
        lines.append("")
    if not sections:
        lines.extend(["No benchmark sections have been run yet.", ""])
    return "\n".join(lines).rstrip() + "\n"


def _write_generated_docs(data: dict[str, Any]) -> None:
    doc = DOCS_FILE.read_text(encoding="utf-8")
    if doc.count(START_MARKER) != 1 or doc.count(END_MARKER) != 1:
        raise RuntimeError(f"Expected exactly one generated-results marker pair in {DOCS_FILE}")
    before, remainder = doc.split(START_MARKER, 1)
    _, after = remainder.split(END_MARKER, 1)
    generated = render_latest_results(data)
    temp_doc = DOCS_FILE.with_suffix(".md.tmp")
    temp_doc.write_text(
        before + START_MARKER + "\n\n" + generated + END_MARKER + after,
        encoding="utf-8",
    )
    temp_doc.replace(DOCS_FILE)


def refresh_docs() -> None:
    if not RESULTS_FILE.is_file():
        raise FileNotFoundError(f"No benchmark results exist at {RESULTS_FILE}")
    data = json.loads(RESULTS_FILE.read_text(encoding="utf-8"))
    _write_generated_docs(data)


def record_section(section: str, payload: dict[str, Any]) -> None:
    if section not in {
        "raw_ray_tracing",
        "openmc_transport",
        "tetmesh",
        "integration",
        "geometry_verification",
    }:
        raise ValueError(f"Unknown benchmark section: {section}")
    if section == "geometry_verification" and not isinstance(payload.get("threads"), int):
        raise ValueError("Geometry-verification results require an integer thread count")
    doc = DOCS_FILE.read_text(encoding="utf-8")
    if doc.count(START_MARKER) != 1 or doc.count(END_MARKER) != 1:
        raise RuntimeError(f"Expected exactly one generated-results marker pair in {DOCS_FILE}")
    RESULTS_FILE.parent.mkdir(parents=True, exist_ok=True)
    if RESULTS_FILE.is_file():
        data = json.loads(RESULTS_FILE.read_text(encoding="utf-8"))
    else:
        data = {"sections": {}}

    now = datetime.now().astimezone().isoformat(timespec="seconds")
    data["updated_at"] = now
    data["metadata"] = {
        "aethermc_revision": _revision(),
        "machine": f"{platform.machine()} / {platform.processor() or platform.system()}",
    }
    data.setdefault("sections", {})[section] = {"updated_at": now, "data": payload}
    temp_file = RESULTS_FILE.with_suffix(".json.tmp")
    temp_file.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    temp_file.replace(RESULTS_FILE)
    _write_generated_docs(data)


if __name__ == "__main__":
    raise SystemExit("Import record_section() from a benchmark runner.")
