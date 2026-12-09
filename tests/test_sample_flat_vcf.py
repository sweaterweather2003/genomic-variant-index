import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "sample_flat_vcf.py"


class SampleFlatVcfTests(unittest.TestCase):
    def _run_sampler(self, source_text, max_rows, seed=42):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "input.vcf"
            target = Path(directory) / "sample.vcf"
            source.write_text(source_text, encoding="utf-8")
            result = subprocess.run(
                [
                    sys.executable, str(SCRIPT), str(source), str(target),
                    "--max-rows", str(max_rows), "--seed", str(seed),
                ],
                check=True, capture_output=True, text=True,
            )
            return target.read_text(encoding="utf-8"), result.stdout

    def test_caps_rows_with_balanced_patient_representation(self):
        rows = [
            f"chr22\t{i}\t.\tA\tG\t50\tPASS\tGENE=G{i};CSQ=missense_variant;CLNSIG=Benign;AF=0.1\tP{patient}\n"
            for patient, total in (("1", 20), ("2", 12), ("3", 8))
            for i in range(1, total + 1)
        ]
        source = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tSAMPLE\n"
            + "".join(rows)
        )

        sampled, output = self._run_sampler(source, max_rows=12)
        data_rows = [line for line in sampled.splitlines() if not line.startswith("#")]
        by_patient = {}
        for line in data_rows:
            patient = line.split("\t")[8]
            by_patient[patient] = by_patient.get(patient, 0) + 1

        self.assertIn("Wrote 12 sampled rows from 3 patients", output)
        self.assertEqual(len(data_rows), 12)
        self.assertEqual(by_patient, {"P1": 4, "P2": 4, "P3": 4})
        self.assertIn("##demo_subset_seed=42", sampled)

    def test_output_is_deterministic_for_same_seed(self):
        source = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tSAMPLE\n"
            + "".join(
                f"chr22\t{i}\t.\tA\tG\t50\tPASS\tGENE=G;CSQ=missense_variant;CLNSIG=Benign;AF=0.1\tP{i % 2}\n"
                for i in range(20)
            )
        )

        first, _ = self._run_sampler(source, max_rows=8, seed=7)
        second, _ = self._run_sampler(source, max_rows=8, seed=7)

        self.assertEqual(first, second)


if __name__ == "__main__":
    unittest.main()
