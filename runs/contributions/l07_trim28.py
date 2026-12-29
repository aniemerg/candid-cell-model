"""TRIM28 self-modification recruits a shared CHD3 NuRD assembly.

R-HSA-3782535, PMID 18082607. Resolve one PHD-mediated cis transfer
to the adjacent bromodomain per functional TRIM28 unit in contact with
ZNF350. No second TRIM28 molecule required. Select CHD3 recognition
of SUMO1. Hold the pair together until editing. Assume unchanged
bulk HDAC activity and no locus-specific transcript or motor response.

At matched charged UBC9 compare 0 and 0.5 U ZNF350. Follow CHD3
remaining for SP3 and alternative localization. Each tagged pair
retains one SUMO1, one TRIM28 and one ZNF350. Held additionally
reserves every CHD3 complex subunit. Editing returns mature SUMO1
and leaves the pair available to dissociate or be tagged again.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.acetylation import Deacetylation
from runs.contributions.l07_chd3 import assembled
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sp3_sumo import Sp3Editing, senp2
from runs.contributions.l09_arf import charged, free, released
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class KapContact(NucleosomeContact):
    source = "R-HSA-3782535. Borrow SP3 1/(U T) association and 2 T mean residence."


class KapAutoTag(DNMT1Conjugation):
    source = "PMID 18082607. Intracomplex reaction at 1/(U T) per pair and charged UBC9."


class KapEditing(Sp3Editing):
    source = "Assume 0.5/T pooled editing of exposed SUMO1, SENP2 proxy at 0.5 U."


trim28, znf350, pair, tagged, held = (
    cell.stock(nucleus, key, U) for key in (
        "free_trim28", "free_znf350", "trim28_znf350", "sumo1_trim28_znf350",
        "sumo1_trim28_znf350_chd3_nurd",
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (trim28, znf350, pair, tagged, held)}
parts: tuple[Component, ...] = (
    KapContact(reader=trim28, free=znf350, bound=pair).named("trim28_znf350_binding"),
    KapAutoTag(loaded=charged, spent=free, reader=pair, modified=tagged),
    KapEditing(tagged=tagged, plain=pair, sumo=released, protease=senp2),
    KapContact(reader=assembled, free=tagged, bound=held).named("trim28_chd3_binding"),
    Deacetylation(catalyst=held, substrate=acetylated, recovered=unmarked).named("trim28_chd3_erase"),
    *(RemodelerAccess(pool=s).named(f"trim28_access_{i}") for i, s in enumerate((trim28, pair, tagged))),
    pt.synthesis(trim28, 0 * U / T, source="Conditional TRIM28 pulse."),
    pt.degradation(trim28, 0.1 / T, source="Borrow PIAS1 free 10 T lifetime and protect complexes."),
)
