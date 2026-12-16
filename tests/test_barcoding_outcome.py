"""Tests for barcoding_outcome.py core functions."""
import importlib.util
from pathlib import Path

import pytest
from beegees.utils.configs import get_package_dir

_script = get_package_dir() / "workflow" / "scripts" / "barcoding_outcome.py"
_spec = importlib.util.spec_from_file_location("bc_outcome", _script)
bc_outcome = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bc_outcome)


class TestDetermineOutcome:
    def test_pass_when_yes_present(self):
        rows = [{"selected": "YES"}, {"selected": "NO"}]
        assert bc_outcome.determine_outcome(rows) == "PASS"

    def test_partial_when_only_no(self):
        rows = [{"selected": "NO"}, {"selected": "NO"}]
        assert bc_outcome.determine_outcome(rows) == "PARTIAL"

    def test_fail_when_no_rows(self):
        assert bc_outcome.determine_outcome([]) == "FAIL"

    def test_fail_when_neither_yes_nor_no(self):
        rows = [{"selected": "NA"}, {"selected": ""}]
        assert bc_outcome.determine_outcome(rows) == "FAIL"

    def test_yes_takes_priority_over_no(self):
        rows = [{"selected": "NO"}, {"selected": "YES"}, {"selected": "NO"}]
        assert bc_outcome.determine_outcome(rows) == "PASS"

    def test_whitespace_stripped(self):
        rows = [{"selected": " YES "}]
        assert bc_outcome.determine_outcome(rows) == "PASS"


class TestLookupObservedTaxonomy:
    def test_exact_match(self):
        result = bc_outcome.lookup_observed_taxonomy(
            "BOLD123", "BOLD123|Apis mellifera;BOLD456|Bombus terrestris"
        )
        assert result == "BOLD123|Apis mellifera"

    def test_no_match_returns_na(self):
        result = bc_outcome.lookup_observed_taxonomy(
            "BOLD999", "BOLD123|Apis mellifera;BOLD456|Bombus terrestris"
        )
        assert result == "NA"

    def test_empty_hit_returns_na(self):
        assert bc_outcome.lookup_observed_taxonomy("", "BOLD123|Apis mellifera") == "NA"

    def test_empty_taxonomy_returns_na(self):
        assert bc_outcome.lookup_observed_taxonomy("BOLD123", "") == "NA"

    def test_none_hit_returns_na(self):
        assert bc_outcome.lookup_observed_taxonomy(None, "BOLD123|Apis mellifera") == "NA"

    def test_whitespace_hit_returns_na(self):
        assert bc_outcome.lookup_observed_taxonomy("   ", "BOLD123|Apis mellifera") == "NA"


class TestObservedTaxonomyForRow:
    """A row without a matching hit falls back to the first obs_taxonomy entry."""

    OBS = ("BOLD:AAA0001: Homo sapiens (species), Homo (genus), Hominidae (family), Primates (order); "
           "BOLD:AAA0002: Ecdyonurus venosus (species), Ecdyonurus (genus), Heptageniidae (family), "
           "Ephemeroptera (order)")
    HUMAN = "BOLD:AAA0001: Homo sapiens (species), Homo (genus), Hominidae (family), Primates (order)"
    MAYFLY = ("BOLD:AAA0002: Ecdyonurus venosus (species), Ecdyonurus (genus), Heptageniidae (family), "
              "Ephemeroptera (order)")

    def test_matching_hit_is_looked_up(self):
        row = {"top_matching_hit": "BOLD:AAA0002", "obs_taxonomy": self.OBS}
        assert bc_outcome.observed_taxonomy_for_row(row) == self.MAYFLY

    @pytest.mark.parametrize("no_hit", ["null", "", "No hits", "  null  "])
    def test_no_matching_hit_uses_first_obs_entry(self, no_hit):
        row = {"top_matching_hit": no_hit, "obs_taxonomy": self.OBS}
        assert bc_outcome.observed_taxonomy_for_row(row) == self.HUMAN

    def test_missing_column_uses_first_obs_entry(self):
        assert bc_outcome.observed_taxonomy_for_row({"obs_taxonomy": self.OBS}) == self.HUMAN

    def test_no_matching_hit_and_no_obs_is_na(self):
        assert bc_outcome.observed_taxonomy_for_row({"top_matching_hit": "null", "obs_taxonomy": ""}) == "NA"


class TestGetTaxonomyInfoWithoutMatchingHit:
    OBS1 = TestObservedTaxonomyForRow.OBS
    HUMAN = TestObservedTaxonomyForRow.HUMAN

    def test_partial_reports_best_overall_hit(self):
        rows = [
            {"selected": "NO", "match_taxonomy": "NO", "top_matching_hit": "", "obs_taxonomy": self.OBS1},
            {"selected": "NO", "match_taxonomy": "NO", "top_matching_hit": "", "obs_taxonomy": self.OBS1},
        ]
        expected, observed = bc_outcome.get_taxonomy_info(rows, "PARTIAL", {"PROC1": "exp"}, "PROC1")
        assert expected == "exp"
        assert observed == self.HUMAN  # de-duplicated across rows

    def test_partial_with_no_hits_is_na(self):
        rows = [{"selected": "NO", "match_taxonomy": "NO", "top_matching_hit": "", "obs_taxonomy": ""}]
        assert bc_outcome.get_taxonomy_info(rows, "PARTIAL", {}, "PROC1") == ("", "NA")

    def test_pass_uses_matching_hit(self):
        mayfly = TestObservedTaxonomyForRow.MAYFLY
        rows = [
            {"selected": "NO", "match_taxonomy": "NO", "top_matching_hit": "", "obs_taxonomy": self.OBS1},
            {"selected": "YES", "match_taxonomy": "YES", "top_matching_hit": "BOLD:AAA0002", "obs_taxonomy": self.OBS1},
        ]
        assert bc_outcome.get_taxonomy_info(rows, "PASS", {}, "PROC1") == ("", mayfly)
