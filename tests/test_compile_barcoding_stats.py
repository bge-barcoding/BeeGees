"""Tests for compile_barcoding_stats.py: header/name parsing, mode detection, and the header join end to end."""
import csv
import importlib.util
from pathlib import Path
from beegees.utils.configs import get_package_dir

_script = get_package_dir() / "workflow" / "scripts" / "compile_barcoding_stats.py"
_spec = importlib.util.spec_from_file_location("compile_stats", _script)
compile_stats = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(compile_stats)


class TestExtractSampleInfo:
    def test_standard_filename(self):
        base_id, full_id, params = compile_stats.extract_sample_info(
            "BGSNL096-23_r_1.3_s_50_align_BGSNL096-23.fas"
        )
        assert base_id == "BGSNL096-23"
        assert params == "r_1.3_s_50"
        assert full_id == "BGSNL096-23_r_1.3_s_50"

    def test_decimal_r_value(self):
        base_id, full_id, params = compile_stats.extract_sample_info(
            "SAMPLE01_r_1.5_s_100.fasta"
        )
        assert params == "r_1.5_s_100"
        assert base_id == "SAMPLE01"

    def test_integer_r_value(self):
        _, _, params = compile_stats.extract_sample_info("SAMPLE01_r_1_s_50.fasta")
        assert params == "r_1_s_50"

    def test_no_params_returns_base_id_only(self):
        base_id, full_id, params = compile_stats.extract_sample_info("SAMPLE01.fasta")
        assert base_id == "SAMPLE01"
        assert params == ""
        assert full_id == "SAMPLE01"

    def test_extension_stripped(self):
        base_id, _, _ = compile_stats.extract_sample_info("BGSNL096-23_r_1.3_s_50.fas")
        assert base_id == "BGSNL096-23"


class TestExtractCleaningInfo:
    def test_fcleaner_merge_suffix(self):
        base_id, mge_params = compile_stats.extract_cleaning_info(
            "BSNHM002-24_r_1.3_s_50_BSNHM002-24_fcleaner_merge"
        )
        assert base_id == "BSNHM002-24"
        assert "r_1.3_s_50" in mge_params
        assert "fcleaner_merge" in mge_params

    def test_fcleaner_concat_suffix(self):
        base_id, mge_params = compile_stats.extract_cleaning_info(
            "BSNHM002-24_r_1.3_s_50_BSNHM002-24_fcleaner_concat"
        )
        assert "fcleaner_concat" in mge_params

    def test_base_id_extracted(self):
        base_id, _ = compile_stats.extract_cleaning_info(
            "BSNHM002-24_r_1.3_s_50_BSNHM002-24_fcleaner_merge"
        )
        assert base_id == "BSNHM002-24"

    def test_no_params_returns_empty_mge_params(self):
        base_id, mge_params = compile_stats.extract_cleaning_info("SAMPLE01")
        assert base_id == "SAMPLE01"
        assert mge_params == ""


class TestExtractIdAndParamsFromHeader:
    def test_merge_mode(self):
        base_id, mge_params = compile_stats.extract_id_and_params_from_header(
            ">BSNHM004-24_r_1.5_s_50_BSNHM004-24_merge"
        )
        assert base_id == "BSNHM004-24"
        assert "r_1.5_s_50" in mge_params
        assert "merge" in mge_params

    def test_concat_mode(self):
        base_id, mge_params = compile_stats.extract_id_and_params_from_header(
            ">BSNHM004-24_r_1.5_s_50_BSNHM004-24"
        )
        assert base_id == "BSNHM004-24"
        # duplicate base_id should be removed from params
        assert "BSNHM004-24" not in mge_params

    def test_no_gt_prefix(self):
        base_id, mge_params = compile_stats.extract_id_and_params_from_header(
            "BSNHM004-24_r_1.5_s_50_BSNHM004-24_merge"
        )
        assert base_id == "BSNHM004-24"

    def test_fcleaner_merge(self):
        base_id, mge_params = compile_stats.extract_id_and_params_from_header(
            ">BSNHM004-24_r_1.5_s_50_BSNHM004-24_fcleaner_merge"
        )
        assert "fcleaner_merge" in mge_params

    def test_empty_header_returns_none(self):
        base_id, mge_params = compile_stats.extract_id_and_params_from_header("")
        assert base_id is None
        assert mge_params is None


    def test_se_mode(self):
        base_id, mge_params = compile_stats.extract_id_and_params_from_header(
            ">BSNHM004-24_r_1.5_s_50_BSNHM004-24_se"
        )
        assert base_id == "BSNHM004-24"
        assert mge_params == "r_1.5_s_50_se"


class TestDetectPreprocessingMode:
    def test_each_mode_directory(self):
        for mode in ("merge", "concat", "se"):
            path = f"/out/run1/03_barcode_recovery/{mode}_mode/run1_{mode}-stats.csv"
            assert compile_stats.detect_preprocessing_mode([path]) == mode

    def test_none_and_empty_paths_ignored(self):
        path = "/out/run1/03_barcode_recovery/se_mode/logs/mge/alignment_files.log"
        assert compile_stats.detect_preprocessing_mode([None, "", path]) == "se"

    def test_no_mode_directory(self):
        assert compile_stats.detect_preprocessing_mode(["/out/run1/stats.csv", None]) is None

    def test_only_whole_directory_names_count(self):
        # "se_mode" inside another directory name must not be read as SE mode,
        # and "merge_mode" inside one must not hide the real se_mode directory.
        assert compile_stats.detect_preprocessing_mode(["/data/close_mode/stats.csv"]) is None
        path = "/data/my_merge_mode_tests/03_barcode_recovery/se_mode/stats.csv"
        assert compile_stats.detect_preprocessing_mode([path]) == "se"

    def test_case_insensitive(self):
        assert compile_stats.detect_preprocessing_mode(["/out/SE_MODE/stats.csv"]) == "se"


_rename_script = get_package_dir() / "workflow" / "scripts" / "rename_headers.py"
_rename_spec = importlib.util.spec_from_file_location("rename_headers", _rename_script)
rename_headers = importlib.util.module_from_spec(_rename_spec)
_rename_spec.loader.exec_module(rename_headers)


class TestSummariseFastaHeaderJoin:
    """
    End-to-end: in every preprocessing mode, both the raw (MGE) and the cleaned
    (fasta_cleaner) consensus rows must find their FASTA header. The raw header is
    written by rename_headers.py itself, so the test breaks if the two scripts
    disagree on the mode suffix (as SE mode did: raw SE rows got fasta_header = null).
    """
    SAMPLE = "BSNHM002-24"

    def _build_run(self, tmp_path, mode):
        sample = self.SAMPLE
        mode_dir = tmp_path / "03_barcode_recovery" / f"{mode}_mode"
        for sub in ("alignment", "out", "consensus", "fasta_cleaner", "logs/mge"):
            (mode_dir / sub).mkdir(parents=True)

        alignment = mode_dir / "alignment" / f"{sample}_r_1.3_s_50_align_{sample}.fas"
        alignment.write_text(">read1\nACGTACGTAC\n>read2\nACGTACGTAC\n")
        alignment_log = mode_dir / "logs" / "mge" / "alignment_files.log"
        alignment_log.write_text(f"{alignment}\n")
        (mode_dir / "out" / f"{sample}_r_1.3_s_50_summary.out").write_text(
            "Number of input sequences: 100\n"
        )

        # Raw consensus combined FASTA, with headers written by rename_headers.py
        raw_consensus = mode_dir / "consensus" / f"{sample}_r_1.3_s_50_con_{sample}.fas"
        raw_consensus.write_text(">Consensus\nACGTACGTAC\n")
        pre_fasta = mode_dir / "consensus" / f"run1_cons_combined-{mode}.fasta"
        _, error = rename_headers.process_file(
            (str(raw_consensus), str(pre_fasta), mode, str(tmp_path / "rename.log"))
        )
        assert error is None

        # Cleaned consensus, named as 05_consensus_generator.py names it
        cleaned_name = f"{sample}_r_1.3_s_50_{sample}_fcleaner_{mode}"
        post_fasta = mode_dir / "fasta_cleaner" / "cleaned_cons_combined.fasta"
        post_fasta.write_text(f">{cleaned_name}\nACGTACGTAC\n")
        cleaning_csv = mode_dir / "fasta_cleaner" / "combined_statistics.csv"
        cleaning_csv.write_text(
            "sample_name,removed_human,removed_at_distance,removed_outliers,removed_reference,"
            "cleaned_reads,final_ambig_bases,cov_percent,cov_avg,cov_max,cov_min,cov_med\n"
            f"{cleaned_name},0,0,0,0,2,0,100,2,2,2,2\n"
        )

        output = mode_dir / f"run1_{mode}-stats.csv"
        compile_stats.summarise_fasta(
            str(alignment_log), str(output), str(mode_dir / "out"),
            cleaning_csv=str(cleaning_csv), pre_fasta=str(pre_fasta), post_fasta=str(post_fasta),
        )
        with open(output, newline="") as fh:
            return {row["Filename"]: row for row in csv.DictReader(fh)}

    def _check_mode(self, tmp_path, mode):
        sample = self.SAMPLE
        rows = self._build_run(tmp_path, mode)
        raw = rows[f"{sample}_r_1.3_s_50_{sample}"]
        cleaned = rows[f"{sample}_r_1.3_s_50_{sample}_fcleaner_{mode}"]

        assert raw["mge_params"] == f"r_1.3_s_50_{mode}"
        assert raw["fasta_header"] == f">{sample}_r_1.3_s_50_{sample}_{mode}"
        assert raw["n_reads_in"] == "100"
        assert cleaned["mge_params"] == f"r_1.3_s_50_fcleaner_{mode}"
        assert cleaned["fasta_header"] == f">{sample}_r_1.3_s_50_{sample}_fcleaner_{mode}"

    def test_merge_mode(self, tmp_path):
        self._check_mode(tmp_path, "merge")

    def test_concat_mode(self, tmp_path):
        self._check_mode(tmp_path, "concat")

    def test_se_mode(self, tmp_path):
        self._check_mode(tmp_path, "se")
