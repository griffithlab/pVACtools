import unittest
import os
import tempfile
import json
from pvactools.tools.pvaccompare.runners.run_compare_unaggregated_tsv import main


# python -m unittest tests/test_compare_unaggregated_tsv.py
# python -m unittest discover -s tests
class TestRunCompareUnaggregatedTSV(unittest.TestCase):
    def setUp(self):
        self.input_file1 = tempfile.NamedTemporaryFile(delete=False, suffix=".tsv")
        self.input_file2 = tempfile.NamedTemporaryFile(delete=False, suffix=".tsv")
        self.temp_dir = tempfile.TemporaryDirectory()
        self.columns_to_compare = [
            "Biotype",
            "Median MT IC50 Score",
            "Median WT IC50 Score",
            "Median MT Percentile",
            "Median WT Percentile",
            "WT Epitope Seq",
            "Tumor DNA VAF",
            "Tumor RNA Depth",
            "Tumor RNA VAF",
            "Gene Expression",
        ]
        self.output_path = self.temp_dir.name
        self.file_name = "unaggregated_data.json"
        self.data_dir = "tests/test_data/pvaccompare/"
        self.class_type = "1"

    def tearDown(self):
        os.remove(self.input_file1.name)
        os.remove(self.input_file2.name)
        self.temp_dir.cleanup()

    def test_identical_files(self):
        with open(self.data_dir + "unaggregated_input1.tsv", "r") as f:
            content = f.read()
        self.input_file1.write(content.encode())
        self.input_file2.write(content.encode())
        self.input_file1.close()
        self.input_file2.close()

        with self.assertLogs(level="INFO") as log:
            main(
                self.input_file1.name,
                self.input_file2.name,
                self.columns_to_compare,
                self.output_path,
                self.class_type,
            )
        self.assertIn("INFO:root:The Unaggregated TSV files are identical.", log.output)

    def test_different_files(self):
        expected_output_path = self.data_dir + "unaggregated_expected_output.json"

        with open(self.data_dir + "unaggregated_input1.tsv", "r") as f:
            content1 = f.read()
        with open(self.data_dir + "unaggregated_input2.tsv", "r") as f:
            content2 = f.read()

        self.input_file1.write(content1.encode())
        self.input_file2.write(content2.encode())
        self.input_file1.close()
        self.input_file2.close()

        with self.assertLogs(level="INFO") as log:
            main(
                self.input_file1.name,
                self.input_file2.name,
                self.columns_to_compare
                + ["Extra Column"]
                + ["modified_asparagine_proline_bond_count"],
                self.output_path,
                self.class_type,
            )
        self.assertIn(
            "INFO:root:• Column dropped: 'Extra Column' is not present in either file",
            log.output,
        )
        self.assertIn(
            "INFO:root:• Column dropped: 'modified_asparagine_proline_bond_count' is only present in file 2",
            log.output,
        )

        with open(f"{self.output_path}/{self.file_name}") as f1, open(
            expected_output_path
        ) as f2:
            output_json_data = json.load(f1)
            expected_output = json.load(f2)

        output_json_data.pop("input_file1", None)
        output_json_data.pop("input_file2", None)
        expected_output.pop("input_file1", None)
        expected_output.pop("input_file2", None)

        self.assertEqual(output_json_data, expected_output)

    def test_columns_missing(self):
        expected_output_path = self.data_dir + "unaggregated_col_dropped_output.json"

        with open(self.data_dir + "unaggregated_input1.tsv", "r") as f:
            content1 = f.read()
        with open(self.data_dir + "unaggregated_input3.tsv", "r") as f:
            content2 = f.read()

        self.input_file1.write(content1.encode())
        self.input_file2.write(content2.encode())
        self.input_file1.close()
        self.input_file2.close()

        with self.assertLogs(level="INFO") as log:
            main(
                self.input_file1.name,
                self.input_file2.name,
                self.columns_to_compare,
                self.output_path,
                self.class_type,
            )
        expected_logs = [
            "INFO:root:• Column dropped: 'Median MT IC50 Score' is only present in file 1",
            "INFO:root:• Column dropped: 'Median WT IC50 Score' is only present in file 1",
        ]

        for expected_log in expected_logs:
            self.assertIn(expected_log, log.output)

        with open(f"{self.output_path}/{self.file_name}") as f1, open(
            expected_output_path
        ) as f2:
            output_json_data = json.load(f1)
            expected_output = json.load(f2)

        output_json_data.pop("input_file1", None)
        output_json_data.pop("input_file2", None)
        expected_output.pop("input_file1", None)
        expected_output.pop("input_file2", None)

        self.assertEqual(output_json_data, expected_output)

    def test_renamed_columns(self):
        renamed_columns = {
            "NetMHCpanEL WT Score": "NetMHCpanEL WT Presentation Score",
            "NetMHCpanEL MT Score": "NetMHCpanEL MT Presentation Score",
        }

        with open(self.data_dir + "unaggregated_input1.tsv", "r") as f:
            content1 = f.read()

        header, body = content1.split("\n", 1)
        columns = header.split("\t")
        for old_name in renamed_columns:
            self.assertIn(old_name, columns)
        new_header = "\t".join(renamed_columns.get(col, col) for col in columns)
        content2 = new_header + "\n" + body

        self.input_file1.write(content1.encode())
        self.input_file2.write(content2.encode())
        self.input_file1.close()
        self.input_file2.close()

        with self.assertLogs(level="INFO") as log:
            main(
                self.input_file1.name,
                self.input_file2.name,
                list(renamed_columns.values()),
                self.output_path,
                self.class_type,
            )

        for old_name, new_name in renamed_columns.items():
            self.assertIn(
                f"INFO:root:\u2022 Renamed '{old_name}' to '{new_name}' in file 1",
                log.output,
            )
        self.assertFalse(any("Column dropped" in message for message in log.output))
        self.assertIn("INFO:root:The Unaggregated TSV files are identical.", log.output)

    def test_renamed_columns_requested_by_old_name(self):
        column = "NetMHCpanEL MT Score"

        with open(self.data_dir + "unaggregated_input1.tsv", "r") as f:
            content1 = f.read()

        lines = content1.split("\n")
        first_entry = lines[1].split("\t")
        first_entry[lines[0].split("\t").index(column)] = "0.123456"
        lines[1] = "\t".join(first_entry)
        content2 = "\n".join(lines)

        self.input_file1.write(content1.encode())
        self.input_file2.write(content2.encode())
        self.input_file1.close()
        self.input_file2.close()

        main(
            self.input_file1.name,
            self.input_file2.name,
            [column],
            self.output_path,
            self.class_type,
        )

        with open(os.path.join(self.output_path, self.file_name), "r") as f:
            output_json_data = json.load(f)

        self.assertEqual(
            list(output_json_data["differences"]), ["NetMHCpanEL MT Presentation Score"]
        )
