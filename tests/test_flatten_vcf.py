import io
import unittest
from unittest.mock import patch

from scripts.flatten_vcf import flatten


class FlattenVcfTests(unittest.TestCase):
    def test_per_alt_annotations_multiallelic_genotypes_and_intergenic_filter(self):
        source = io.StringIO(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
            "chr1\t100\t.\tA\tC,T,G\t50\tPASS\t"
            "ANN=C|synonymous_variant|LOW|GENE3|GENE3_ID|transcript|x,"
            "T|intron_variant|MODIFIER|GENE1|GENE1_ID|transcript|x,"
            "C|missense_variant|MODERATE|GENE2|GENE2_ID|transcript|x,"
            "G|intergenic_region|MODIFIER|GENEA-GENEB|.|intergenic_region|x;"
            "CLNSIG=Benign,pathogenic;AF=0.1,0.02,0.005\tGT:DP\t1|2|3:30\t0/2:20\n"
        )
        output = io.StringIO()

        with patch("scripts.flatten_vcf._open_vcf", return_value=source):
            flatten("fixture.vcf", output)
        lines = [line.split("\t") for line in output.getvalue().splitlines()
                 if not line.startswith("#")]

        self.assertEqual(len(lines), 3)
        self.assertEqual([(row[4], row[8]) for row in lines],
                         [("C", "S1"), ("T", "S1"), ("T", "S2")])
        self.assertIn("GENE=GENE2;CSQ=missense_variant;CLNSIG=Pathogenic;AF=0.100000", lines[0][7])
        self.assertIn("GENE=GENE1;CSQ=intron_variant;CLNSIG=Pathogenic;AF=0.020000", lines[1][7])
        self.assertNotIn("GENEA-GENEB", output.getvalue())

    def test_existing_flattened_info_fallback(self):
        source = io.StringIO(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t101\t.\tA\tG\t50\tPASS\t"
            "GENE=GENE1;CSQ=missense_variant;CLNSIG=Pathogenic;AF=0.0001\tGT\t0/1\n"
        )
        output = io.StringIO()
        with patch("scripts.flatten_vcf._open_vcf", return_value=source):
            flatten("fixture.vcf", output)
        row = next(line for line in output.getvalue().splitlines() if not line.startswith("#"))
        self.assertIn("GENE=GENE1;CSQ=missense_variant;CLNSIG=Pathogenic;AF=0.000100", row)


if __name__ == "__main__":
    unittest.main()
