import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import benchmark_docs
from benchmark_docs import record_section, refresh_docs, render_latest_results
from run_raw_raytracing import parse_output


class BenchmarkDocsTests(unittest.TestCase):
    def test_latest_results_render_missing_sections_without_fabricating_values(self):
        rendered = render_latest_results({"sections": {}})
        self.assertIn("No benchmark sections have been run yet.", rendered)
        self.assertNotIn("| PWR", rendered)

    def test_raw_measurements_are_rendered_into_live_results(self):
        rendered = render_latest_results(
            {
                "updated_at": "2027-01-01T18:00:00+06:00",
                "metadata": {"aethermc_revision": "abc123", "machine": "x86_64 / Linux"},
                "sections": {
                    "raw_ray_tracing": {
                        "updated_at": "2027-01-01T18:00:00+06:00",
                        "data": {
                            "models": [
                                {
                                    "name": "PWR",
                                    "mfp_cm": 1.5,
                                    "rays": 100,
                                    "modes": {
                                        "faceted": {
                                            "single_finite_ns": 10.0,
                                            "single_infinite_ns": 20.0,
                                            "multi_finite_mrays": 3.0,
                                            "multi_infinite_mrays": 2.0,
                                            "build_ms": 1.0,
                                            "memory_mib": 4.0,
                                            "misses": 0,
                                        }
                                    },
                                }
                            ]
                        },
                    }
                },
            }
        )
        self.assertIn("| PWR (1.50 cm) | Faceted (Q8) | 100 | 10.00 / 20.00 |", rendered)
        self.assertIn("AetherMC revision: `abc123`", rendered)

    def test_integration_metric_pipes_do_not_break_markdown_tables(self):
        rendered = render_latest_results(
            {
                "sections": {
                    "integration": {
                        "data": {
                            "summary": {"passed": 1, "skipped": 0, "failed": 0},
                            "metrics": [{"name": "result", "output": "A | B"}],
                        }
                    }
                }
            }
        )
        self.assertIn("`A &#124; B`", rendered)

    def test_raw_runner_parses_aethermc_and_xdg_modes(self):
        output = """=== /models/pwr.h5m (MFP=1.5 cm, N=100) ===
  AetherMC Faceted (Q8)  | 1T fin= 10.0 ns | 1T INF= 20.0 ns | 16T fin=  3.0 Mray/s | 16T INF=  2.0 Mray/s | build=  1.0 ms | mem=  4.0 MB | miss=0
  AetherMC Full (ASD)    | 1T fin=  9.0 ns | 1T INF= 18.0 ns | 16T fin=  4.0 Mray/s | 16T INF=  3.0 Mray/s | build=  2.0 ms | mem=  5.0 MB | miss=1
  XDG (Embree 4 + MOAB)  | 1T fin= 11.0 ns | 1T INF= 21.0 ns | 16T fin=  2.0 Mray/s | 16T INF=  1.0 Mray/s | build=  6.0 ms
"""
        result = parse_output(output, "PWR")
        self.assertEqual(result["rays"], 100)
        self.assertEqual(result["modes"]["asd"]["misses"], 1)
        self.assertEqual(result["modes"]["xdg"]["build_ms"], 6.0)

    def test_record_section_updates_json_and_only_the_marked_doc_section(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp = Path(temp_dir)
            results_file = temp / "latest.json"
            docs_file = temp / "benchmarks.md"
            docs_file.write_text(
                "Before\n"
                f"{benchmark_docs.START_MARKER}\nold generated output\n"
                f"{benchmark_docs.END_MARKER}\n"
                "After\n",
                encoding="utf-8",
            )
            with (
                patch.object(benchmark_docs, "RESULTS_FILE", results_file),
                patch.object(benchmark_docs, "DOCS_FILE", docs_file),
                patch.object(benchmark_docs, "_revision", return_value="abc123"),
            ):
                record_section("raw_ray_tracing", {"models": []})
                original_timestamp = json.loads(results_file.read_text())["updated_at"]
                docs_file.write_text(
                    docs_file.read_text().replace("### Raw CAD ray tracing", "stale output"),
                    encoding="utf-8",
                )
                refresh_docs()
            doc = docs_file.read_text(encoding="utf-8")
            data = json.loads(results_file.read_text(encoding="utf-8"))
            self.assertIn("### Raw CAD ray tracing", doc)
            self.assertNotIn("No benchmark sections have been run yet.", doc)
            self.assertTrue(doc.startswith("Before\n"))
            self.assertTrue(doc.endswith("After\n"))
            self.assertEqual(data["sections"]["raw_ray_tracing"]["data"]["models"], [])
            self.assertEqual(data["updated_at"], original_timestamp)


if __name__ == "__main__":
    unittest.main()
