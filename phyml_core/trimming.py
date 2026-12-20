"""Built-in alignment trimming (gap-threshold, smart-gap ClipKIT-style, and strict no-gaps)."""
from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Sequence

from . import alignment

_GAP_CHARS = frozenset({'-', '.', '?', ' '})
_AMBIG_NT = frozenset({'N', 'R', 'Y', 'S', 'W', 'K', 'M', 'B', 'D', 'H', 'V'})
_AMBIG_AA = frozenset({'X', 'B', 'Z', 'J', '*'})


def _missing_chars(datatype: str) -> frozenset[str]:
    return _GAP_CHARS | (_AMBIG_AA if datatype == 'aa' else _AMBIG_NT)


def is_parsimony_informative(column: Sequence[str], datatype: str = 'nt') -> bool:
    """True if at least two distinct unambiguous states each appear >= 2 times."""
    missing = _missing_chars(datatype)
    counts = Counter(c for c in column if c not in missing)
    return sum(1 for v in counts.values() if v >= 2) >= 2


def trim_mask(seqs: Sequence[str], mode: str = 'gappy', max_gap: float = 0.5,
              datatype: str = 'nt') -> list[bool]:
    """Return a boolean mask of length L (`True` = keep column).

    Modes:
      - ``'gappy'``: keep columns with gap/missing fraction <= ``max_gap``.
      - ``'smart-gap'``: keep parsimony-informative and constant columns with
        gap fraction <= ``max_gap``; drop noisy singleton-only columns when
        gap fraction > min(0.25, max_gap) or all non-gap characters are unique.
      - ``'strict'``: keep only columns with zero gaps/missing characters.
    """
    if not seqs:
        return []
    length = len(seqs[0])
    if any(len(s) != length for s in seqs):
        raise ValueError('sequences must be aligned (equal length)')
    n = len(seqs)
    missing = _missing_chars(datatype)
    mask: list[bool] = []
    for col_idx in range(length):
        col = [s[col_idx] for s in seqs]
        n_gap = sum(1 for c in col if c in _GAP_CHARS)
        n_miss = sum(1 for c in col if c in missing)
        gap_frac = n_gap / n
        if mode == 'strict':
            mask.append(n_miss == 0)
            continue
        if gap_frac > max_gap or n_miss == n:
            mask.append(False)
            continue
        if mode == 'gappy':
            mask.append(True)
            continue
        if mode == 'smart-gap':
            counts = Counter(c for c in col if c not in missing)
            if not counts:
                mask.append(False)
            elif len(counts) == 1:
                mask.append(True)  # constant site
            elif sum(1 for v in counts.values() if v >= 2) >= 2:
                mask.append(True)  # parsimony-informative site
            else:
                # Autapomorphy / singleton-only site: keep only if low-gap and not all-unique noise.
                has_majority = max(counts.values()) >= 2
                mask.append(has_majority and gap_frac <= min(0.25, max_gap))
            continue
        raise ValueError(f'unknown trimming mode: {mode}')
    return mask


def trim_summary(seqs: Sequence[str], mask: Sequence[bool], datatype: str = 'nt') -> dict:
    """Compute before/after site counts, gap fractions, and parsimony-informative counts."""
    total = len(mask)
    kept_indices = [i for i, keep in enumerate(mask) if keep]
    kept = len(kept_indices)
    n = len(seqs)

    def stats(indices: list[int]) -> tuple[float, int]:
        if not indices or n == 0:
            return 0.0, 0
        gaps = 0
        informative = 0
        for j in indices:
            col = [s[j] for s in seqs]
            gaps += sum(1 for c in col if c in _GAP_CHARS)
            if is_parsimony_informative(col, datatype):
                informative += 1
        return gaps / (n * len(indices)), informative

    gap_before, inf_before = stats(list(range(total)))
    gap_after, inf_after = stats(kept_indices)
    return {
        'total_sites': total,
        'kept_sites': kept,
        'removed_sites': total - kept,
        'gap_before': gap_before,
        'gap_after': gap_after,
        'informative_before': inf_before,
        'informative_after': inf_after,
    }


def trim_fasta(input_path: str | Path, output_path: str | Path, mode: str = 'gappy',
               max_gap: float = 0.5, datatype: str = 'nt') -> dict:
    """Trim an aligned FASTA file and write the kept columns to ``output_path``."""
    records = alignment.read_fasta(str(input_path))
    seqs = [str(r.seq).upper().replace('.', '-') for r in records]
    mask = trim_mask(seqs, mode=mode, max_gap=max_gap, datatype=datatype)
    summary = trim_summary(seqs, mask, datatype=datatype)
    if summary['kept_sites'] == 0:
        raise ValueError('trimming removed all alignment sites')
    kept_idx = [i for i, k in enumerate(mask) if k]
    out_lines = []
    for rec, seq in zip(records, seqs):
        trimmed = ''.join(seq[i] for i in kept_idx)
        out_lines.append(f'>{rec.id}\n{trimmed}\n')
    Path(output_path).write_text(''.join(out_lines), encoding='utf-8')
    return summary
