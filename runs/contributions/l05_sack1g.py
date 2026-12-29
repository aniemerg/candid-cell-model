"""A6ND36 SACK1G (PAWS1, FAM83G). A SMAD4-independent partner of SMAD1.

Vogt et al. 2014 (PMID 24554596, Open Biol; human cell lines and
in vitro kinase assays): PAWS1 associates with SMAD1 without SMAD4,
a type I BMP receptor kinase (ALK3 in the assays) phosphorylates PAWS1
on Ser610 after BMP, and PAWS1 supports some BMP target genes in cells
lacking SMAD4. UniProt places the SMAD1 contact on the MH2 domain.

Recruited partner: SMAD1. The entry does not fix the phosphorylation
state of the SMAD1 that binds. The activated form of l07_smad is used
here, the reading that matters for BMP output, so the pair competes
with SMAD4 for the same pulse. Replaceable. Second step affected:
SMAD4-dependent trimer entry, second order in activated SMAD1, and
the CBP recruitment that follows.

Receptor step: the active type I receptor of l03_acvr2a (ALK2 stands
in for the type I BMP receptors of this cell) marks PAWS1, free or
paired, with one ATP per mark. The receptor is retained. Ser610 is
assumed not to change SMAD1 binding, so marked and unmarked PAWS1 bind
alike. The marked pair is the SMAD4-independent output. Its targets
are not modeled, and marks are not removed in this pulse.

The CK1-alpha anchoring role (PMID 29789297) is outside this module.
Conditional on PAWS1 supply, empty by default. Compare nuclear
SMAD1-SMAD4 and its CBP complex at equal BMP input across PAWS1.
Illustrative, untested.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    reads_amount, spend,
)
from runs.contributions.l03_acvr2a import activated
from runs.contributions.l07_smad import smad1_p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Smad1Partner(Component):
    source = (
        "A6ND36 GO:0030509 IDA, PMID 24554596. No affinity or kinase "
        "rate is converted. Borrowed: the 1/(U T) capture and 2 T "
        "residence of l07_smad coactivator recruitment, and the "
        "l03_acvr2a writing scale 0.5/(U² T) at unit receptor and ATP. "
        "Assumed: one SMAD1 per PAWS1 and binding independent of the "
        "Ser610 mark."
    )
    receptor: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    smad: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    output: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    writing = parameter(0.5 / (U * U * T), nonnegative=True)
    bind_plain = cycle(rate=capture * plain * smad,
                       per_cycle=[move(1, plain, pair), spend(1, smad)], publish_extent=True)
    part_plain = cycle(rate=release * pair,
                       per_cycle=[move(1, pair, plain), form(1, smad)])
    bind_marked = cycle(rate=capture * marked * smad,
                        per_cycle=[move(1, marked, output), spend(1, smad)])
    part_marked = cycle(rate=release * output,
                        per_cycle=[move(1, output, marked), form(1, smad)])
    mark_free = cycle(rate=writing * receptor * plain * atp,
                      per_cycle=[move(1, plain, marked), move(1, atp, adp)])
    mark_pair = cycle(rate=writing * receptor * pair * atp,
                      per_cycle=[move(1, pair, output), move(1, atp, adp)], publish_extent=True)


plain, marked, pair, output = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_sack1g", "sack1g_ps610", "sack1g_phospho_smad1", "sack1g_ps610_phospho_smad1",
    )
)
route = Smad1Partner(
    receptor=activated, plain=plain, marked=marked, smad=smad1_p, pair=pair, output=output,
    atp=atp_c, adp=adp_c,
).named("l05b_sack1g_smad1")
parts: tuple[Component, ...] = (
    route,
    synthesis(plain, 0 * U / T, source="Optional PAWS1 input. No Translation makes it."),
    degradation(plain, 0.05 / T, source="Assumed 20 T lifetime of free unmarked PAWS1."),
    Access(pool=plain).named("l05b_sack1g_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
