from pathlib import Path

import pandas as pd
import pytest
import yaml

from aos.preflight import Preflight


class TestPreflight:
    def test_samplesheets(self, sspath):
        # Bam files present
        Preflight.validate_samplesheet(
            sspath / "correct.tsv", sspath / "bamdir_correct"
        )
        # Bam files missing
        with pytest.raises(AssertionError):
            Preflight.validate_samplesheet(
                sspath / "correct.tsv", sspath / "bamdir_incorrect"
            )

    def test_replicates(self, tmp_path):
        # Batch = replicate: one sample per time and batch, but replicates per timepoint.
        ss = pd.DataFrame({"sample": [f"s{i}" for i in range(6)], "time": [0, 0, 1, 1, 2, 2], "batch": ["b0", "b1"] * 3})
        comp = {
            "gp": {"type": "timecourse", "time": "time", "time_type": "continuous"},
            "lrt": {"type": "reduced", "design": "~batch + time", "reduced": "~batch"},
        }
        (tmp_path / "comp.yaml").write_text(yaml.dump(comp))
        ss.to_csv(tmp_path / "ss.tsv", sep="\t", index=False)
        Preflight.validate_comparison(tmp_path / "comp.yaml", tmp_path / "ss.tsv")
        # One sample per timepoint.
        ss.iloc[::2].to_csv(tmp_path / "ss.tsv", sep="\t", index=False)
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(tmp_path / "comp.yaml", tmp_path / "ss.tsv")

    def test_reduced_interaction(self, comppath, tmp_path):
        # A reduced model may hold interaction terms.
        comp = {"lrt": {"type": "reduced", "design": "~time*treatment + genotype", "reduced": "~time*treatment"}}
        (tmp_path / "comp_reduced_int.yaml").write_text(yaml.dump(comp))
        Preflight.validate_comparison(tmp_path / "comp_reduced_int.yaml", comppath / "ss.tsv")

    def test_optionalpath(self):
        assert Preflight.optional_paths(None) is None
        assert Preflight.optional_paths("test") == Path("test")

    def test_bamdir_validation(self, bampath):
        # Correct bam directory
        Preflight.validate_samples(bampath / "goodbam")
        # Incorrect bam directory
        with pytest.raises(AssertionError):
            Preflight.validate_samples(bampath / "badbam")
        # Incorrect cram directory
        with pytest.raises(AssertionError):
            Preflight.validate_samples(bampath / "badcram")

    def test_mitostring_validation(self, fnapath):
        # Correct mitostring
        Preflight.validate_mitostring(
            fnapath / "test.fa", "chrM", fnapath / "rar_good.bed"
        )
        # Incorrect mitostring
        with pytest.raises(AssertionError):
            Preflight.validate_mitostring(
                fnapath / "test.fa", "MT", fnapath / "rar_good.bed"
            )
        # Mitostring in rar file
        Preflight.validate_mitostring(
            fnapath / "test.fa", "chrM", fnapath / "rar_good.bed"
        )
        # Mitostring not in rar file
        with pytest.raises(AssertionError):
            Preflight.validate_mitostring(
                fnapath / "test.fa", "chrM", fnapath / "rar_bad.bed"
            )

    def test_comparison_validation(self, comppath):
        ss = comppath / "ss.tsv"
        # Correct comp
        Preflight.validate_comparison(comppath / "comp.yaml", ss)
        # no type
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_notype.yaml", ss)
        # wrong type
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_wrongtype.yaml", ss)
        # notilde
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_notilde.yaml", ss)
        # var not in ss
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_varnotins.yaml", ss)
        # Marginality principle
        _ = Preflight.validate_comparison(comppath / "comp_margprin.yaml", ss)
        assert len(_) == 1

    def test_comparison_twogroup(self, comppath):
        ss = comppath / "ss.tsv"
        # Not two groups
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_tg_not2.yaml", ss)
        # wrong factor (not in ss)
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_tg_wrongfactor.yaml", ss)
        # wrong level (not in ss)
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_tg_wronglevel.yaml", ss)
        # wrong level (not in ss) for list
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_tg_wronglevel2.yaml", ss)

    def test_comparison_lrt(self, comppath):
        ss = comppath / "ss.tsv"
        # lrt
        Preflight.validate_comparison(comppath / "comp_lrt.yaml", ss)
        # lrt - noreduced
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_lrt_noreduced.yaml", ss)
        # lrt - notilde
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_lrt_notilde.yaml", ss)
        # lrt - wrong reduced factor
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_lrt_wrongreduced.yaml", ss)
        # lrt - reduced not reduced
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(
                comppath / "comp_lrt_reducednotreduced.yaml", ss
            )
        # lrt - notnested
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_lrt_notnested.yaml", ss)

    def test_comparison_gp(self, comppath):
        ss = comppath / "ss.tsv"
        # gp
        Preflight.validate_comparison(comppath / "comp_gp.yaml", ss)
        # gp - notime
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_gp_notime.yaml", ss)
        # gp - notime_type
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_gp_notime_type.yaml", ss)
        # gp - wrong type
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_gp_wrongtime_type.yaml", ss)
        # gp - wrong time
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_gp_wrongtime.yaml", ss)
        # gp - ordinal
        Preflight.validate_comparison(comppath / "comp_gp_ordinal.yaml", ss)
        # gp - noorder
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_gp_noorder.yaml", ss)
        # gp - order wrong level
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_gp_ord_wronglevel.yaml", ss)
        # gp - interactionstr and list
        Preflight.validate_comparison(comppath / "comp_gp_interactionstr.yaml", ss)
        Preflight.validate_comparison(comppath / "comp_gp_interactionlist.yaml", ss)
        # gp - interaction wrong type, str, list
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_gp_interactionwrongstr.yaml", ss)
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_gp_interactionwronglist.yaml", ss)
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_gp_interactionwrongtype.yaml", ss)
        # gp - common baseline, wrong type, without interaction
        Preflight.validate_comparison(comppath / "comp_gp_commonbaseline.yaml", ss)
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_gp_commonbaselinewrongtype.yaml", ss)
        with pytest.raises(AssertionError):
            Preflight.validate_comparison(comppath / "comp_gp_commonbaselinenoint.yaml", ss)
