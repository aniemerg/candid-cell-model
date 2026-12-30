"""Map the existing protein owner to synthesis and loss of the 20 free amino acids.

Start from the same 225 pg HeLa abundance panel and separate 25 pg complement as
runs.hela.expression.cohorts. No second protein source, half-life or dilution law.
The archived MANE counts identify representative proteins, not expressed isoforms.
"""

import json
import re
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from runs.hela.context import ID, INPUTS
from runs.hela.expression import BASE_GROWTH, MITO, RIBOSOME, _read
from runs.hela.metabolism import EXTENDED

from .units import AA, DATA, MOLECULES_PER_FMOL


@dataclass(frozen=True)
class Member:
    accession: str
    gene: str
    cohort: str
    copies: float
    length: int
    loss_h: float
    counts: np.ndarray | None
    turnover_evidence: str


@lru_cache(maxsize=1)
def members():
    lengths = {r["accession"]: int(r["aa"]) for r in _read(INPUTS / "abundance/copies.csv.gz")}
    typical = json.loads((INPUTS / "turnover/settings.json").read_text())["prior"]["typical"]
    owner = {a: g for g, a in {**ID, **dict(EXTENDED)}.items()}
    counts = {
        r["accession"]: np.array([int(r[a]) for a in AA])
        for r in _read(DATA / "residues/residue_counts.csv")
    }
    # Separate versioned reviewed human UniProt source for the 12
    # represented mitochondrial-genome products. No extra translation.
    counts.update(
        {
            r["accession"]: np.array([int(r[a]) for a in AA])
            for r in _read(DATA / "structural_data/mitochondrial_counts.csv")
            if r["A"]
        }
    )
    result = []
    for r in _read(INPUTS / "turnover/maintenance.csv.gz"):
        a, gene = r["accession"], r["gene"]
        loss = float(r["intrinsic_h_inv"])
        # Mirror the pinned HeLa partition. A different host should pass its
        # own accession-to-cohort map. We reconcile lengths per cohort below.
        if a in owner:
            name = owner[a]
        elif gene.startswith("MT-"):
            name = MITO
        elif re.fullmatch(r"RP[LS](?:P)?\d+[A-Z]?", gene):
            name = RIBOSOME
        else:
            name = (
                "slow" if loss < 0.75 * typical else "fast" if loss > 1.5 * typical else "typical"
            )
        if a in counts and counts[a].sum() != lengths[a]:
            raise ValueError(f"Residue length mismatch for {a}")
        result.append(
            Member(
                a,
                gene,
                name,
                float(r["input_copies"]),
                lengths[a],
                loss,
                counts.get(a),
                r["source_status"],
            )
        )
    return tuple(result)


def site_members(program):
    """Select the same single protein owner in catalysis and clearance."""
    selected = {m.gene: m for m in members() if ";" not in m.gene}
    # Some frozen names are older symbols. Explicit ownership is assigned
    # by accession in the host, and takes precedence over the symbol.
    selected.update({m.cohort: m for m in members() if m.cohort in program.genes})
    return selected


@lru_cache(maxsize=1)
def fractions():
    # Synthesis and intrinsic loss have distinct compositions even when
    # represented by one protein state. Unmatched accessions and unassigned
    # chains borrow the corresponding matched, flux-weighted mixture.
    total = {}
    known = {}
    events = {}
    for m in members():
        weights = m.copies * np.array([BASE_GROWTH + m.loss_h, m.loss_h])
        name = m.cohort
        total.setdefault(name, np.zeros(2))[:] += weights * m.length
        if m.counts is not None:
            known.setdefault(name, np.zeros((2, len(AA))))[:] += np.outer(weights, m.counts)
        events[name] = events.get(name, 0.0) + m.copies
    counts = sum(v for k, v in known.items() if k != MITO)
    prior = counts / counts.sum(axis=1, keepdims=True)
    ratios = {"unassigned": prior}
    coverage = {}
    for name, gross in total.items():
        mapped = known.get(name, np.zeros_like(prior))
        mapped_amount = mapped.sum(axis=1)
        coverage[name] = mapped_amount / gross
        ratios[name] = (mapped + (gross - mapped_amount)[:, None] * prior) / gross[:, None]
    lengths = {n: (v[0] - v[1]) / BASE_GROWTH / events[n] for n, v in total.items()}
    return ratios, coverage, lengths


class Composition:
    """Fixed within-cohort mixtures applied to time-varying chain fluxes."""

    def __init__(self, program):
        ratios, self.coverage, lengths = fractions()
        for n, length in zip(program.names, program.length, strict=True):
            if n != "unassigned" and not np.isclose(lengths[n], length, rtol=1e-10):
                raise ValueError(f"Host cohort differs for {n}")
        self.new = np.stack([ratios[n][0] for n in program.names])
        self.lost = np.stack([ratios[n][1] for n in program.names])
        # MT translation and loss stay in their own host group. Use the
        # matched mitochondrial compositions and their own turnover weights.
        self.mt = ratios[MITO]
        self.budget = program.length * program.budget_h / MOLECULES_PER_FMOL
        # Turiák et al. 2019, doi:10.1038/s41598-019-51428-x, S2.
        # In each cohort allocate present synthesis over the same
        # accession weights used for amino-acid composition. The 67
        # observed Asn sites give candidates, not fractional occupancies.
        sites = {
            r["accession"]: int(r["sites"]) for r in _read(DATA / "genome_data/glycans/sites.csv")
        }
        detected = np.zeros_like(self.budget)
        assigned = np.zeros_like(self.budget)
        for m in members():
            if m.cohort != MITO:
                i = program.names.index(m.cohort)
                weight = m.copies * (BASE_GROWTH + m.loss_h)
                detected[i] += weight * sites.get(m.accession, 0)
                assigned[i] += weight * m.length
        self.sites = self.budget * np.divide(
            detected, assigned, out=np.zeros_like(detected), where=assigned > 0.0
        )
        self.turnover = program.length * program.chains * program.intrinsic / MOLECULES_PER_FMOL
        self.mt_count = program.mt_residues / MOLECULES_PER_FMOL
        self.mt_loss = program.mt.intrinsic

    def request(self, speed, requested_growth):
        """Gross incorporation requested by both translators, fmol/cell/h."""
        mt = self.mt_count * (self.mt_loss + requested_growth)
        return (speed * self.budget) @ self.new, mt * self.mt[0]

    def degradation(self, protein, mito):
        """Only chains actually retired, before the chosen recovery fraction."""
        return (np.maximum(protein, 0) * self.turnover) @ self.lost + (
            max(0.0, mito) * self.mt_count * self.mt_loss
        ) * self.mt[1]


BASES = "ACGU"


@lru_cache(maxsize=1)
def rna_counts():
    """Mature message and rRNA composition in A,C,G,U order, bases/molecule.

    The representative transcripts include UTRs. Bulk message weighting
    follows the existing template allocation proportional to chain births.
    RNA processing loss, poly(A), cap and base modifications stay outside.
    """
    mapped = {
        r["accession"]: np.array([int(r[k]) for k in BASES], dtype=float)
        for r in _read(DATA / "residues/transcript_counts.csv")
    }
    mean = np.zeros(4)
    utr, weight = 0.0, 0.0
    for m in members():
        if m.accession in mapped:
            nt = mapped[m.accession]
            w = m.copies * (BASE_GROWTH + m.loss_h)
            mean += nt * w
            utr += (nt.sum() - 3 * (m.length + 1)) * w
            weight += w
    # No retrieved UTR for an unmatched protein. Use its own ORF length
    # plus the matched mean flanks, and a matched base mixture.
    mean /= mean.sum()
    utr /= weight
    grouped, scale = {}, {}
    for m in members():
        if m.cohort == MITO:
            continue
        nt = mapped.get(m.accession, mean * (3 * (m.length + 1) + utr))
        w = m.copies * (BASE_GROWTH + m.loss_h)
        grouped.setdefault(m.cohort, np.zeros(4))[:] += nt * w
        scale[m.cohort] = scale.get(m.cohort, 0.0) + w
    messages = {k: v / scale[k] for k, v in grouped.items()}
    messages["unassigned"] = mean * (3 * (472 + 1) + utr)
    rrna = np.sum(
        [[int(row[k]) for k in BASES] for row in _read(DATA / "structural_data/rrna_counts.csv")],
        axis=0,
    )
    return messages, rrna
