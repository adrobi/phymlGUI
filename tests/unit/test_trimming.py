"""Unit tests for built-in alignment trimming (phyml_core.trimming)."""
import pytest

from phyml_core import alignment, trimming


def test_gappy_strict_and_smart_gap_modes():
    # Col 0: constant A (0% gap) -> kept in all modes
    # Col 1: informative AA|CC (0% gap) -> kept in all modes
    # Col 2: 75% gaps -> dropped by gappy(0.5), smart-gap(0.5), strict
    # Col 3: 25% gap, informative A,A,-,C,C -> kept by gappy(0.5) & smart-gap(0.5), dropped by strict
    # Col 4: 50% gap, noisy singletons A,C,-,- -> kept by gappy(0.5), dropped by smart-gap(0.5)
    seqs = [
        'AA-AA',
        'AA-AC',
        'AC---',
        'AC-C-',
    ]
    assert trimming.trim_mask(seqs, mode='gappy', max_gap=0.5) == [True, True, False, True, True]
    assert trimming.trim_mask(seqs, mode='strict') == [True, True, False, False, False]
    assert trimming.trim_mask(seqs, mode='smart-gap', max_gap=0.5) == [True, True, False, True, False]

    summary = trimming.trim_summary(seqs, [True, True, False, True, False])
    assert summary['total_sites'] == 5
    assert summary['kept_sites'] == 3
    assert summary['removed_sites'] == 2
    assert summary['gap_after'] < summary['gap_before']


def test_trim_fasta_roundtrip_and_empty_error(tmp_path):
    src = tmp_path / 'in.fa'
    dst = tmp_path / 'out.fa'
    src.write_text('>a\nAA-T\n>b\nAA-T\n>c\nCC-G\n>d\nCC-G\n', encoding='utf-8')
    stats = trimming.trim_fasta(src, dst, mode='strict', datatype='nt')
    assert stats['kept_sites'] == 3 and stats['removed_sites'] == 1
    recs = alignment.read_fasta(str(dst))
    assert [str(r.seq) for r in recs] == ['AAT', 'AAT', 'CCG', 'CCG']

    all_gappy = tmp_path / 'gappy.fa'
    all_gappy.write_text('>a\n----\n>b\n----\n>c\n----\n>d\n----\n', encoding='utf-8')
    with pytest.raises(ValueError, match='removed all'):
        trimming.trim_fasta(all_gappy, dst, mode='gappy', max_gap=0.5)
