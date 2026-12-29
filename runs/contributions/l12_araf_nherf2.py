"""P10398 on Q15599. The Ser303 mark that takes NHERF2 off the apex.

Both records on this signed edge are focused mechanistic studies and
together they name the step. PMID 26310448 (Sauvanet, Garbett and
Bretscher, Mol Biol Cell 2015;26:3615-3627) reports that A-Raf is
required for Ser303 phosphorylation of E3KARP/NHERF2 in mitotic cells,
that the mark raises the exchange dynamics of the tail in vivo, and that
the S303D phosphomimetic cannot substitute for NHERF1 in building
interphase microvilli, while not changing the in vitro interaction with
active ezrin. PMID 26251448 (Yang et al., Biochem J 2015;470:77-90)
places Ser303 in an ERM-binding regulatory sequence 19 residues upstream
of the ERM-binding domain in NHERF2 and reports that phosphorylation
there lowers ezrin-binding affinity, moves apical NHERF2 into the
cytosol, raises microvillar mobility and prevents dexamethasone-
stimulated NHE3 activation.

The discrepancy, recorded rather than resolved. The two papers disagree
on ezrin: one finds no change in the in vitro interaction with active
ezrin for the phosphomimetic, the other a lower ezrin-binding affinity.
What both agree on is the redistribution, apical NHERF2 moving into the
cytosol and becoming more mobile, and that is what is implemented. This
cell carries no ezrin stock, so the step is represented as removal from
the apical NHERF2 cohort rather than as the loss of an ezrin contact,
and the disagreement is left standing beside the code.

What changes for a downstream partner of NHERF2. apical_nherf2 in
l12_nherf2 is the scaffold that pairs two NHE3 transporters with one
ACTN4 dimer under calcium, and l06_lpar2 holds some of the same pool at
occupied LPAR2. A Ser303-marked scaffold is out of that cohort, so fewer
NHE3-NHERF2-ACTN4 clusters form and less sodium-proton exchange is
supported, which is the direction PMID 26251448 reports for NHE3, and
LPAR2 sees less scaffold too. Each mark spends one ATP and the reset
returns one free phosphate.

Values. Measured in the sources: the Ser303 site, its position in the
regulatory sequence, the A-Raf requirement in mitotic cells, the
redistribution of apical NHERF2 and the loss of stimulated NHE3
activation. Not in them: any rate, site occupancy or affinity for this
reaction. Borrowed: the 1/(U T) maximum per site at unit ATP that
l10_araf uses for MEK1 on the RAF1 timescale, with one ATP per mark and
the same 1 U saturation scale. Assumed: an effective 0.5/T reset for an
unidentified phosphatase, which keeps the marked pool finite and returns
the scaffold, and that a marked scaffold is unavailable to cluster
formation. The record places A-Raf as required for the mark rather than
showing a direct kinase reaction, so this single transfer lumps any
intervening kinase; that is what the effective rate absorbs. The mitotic
context is carried by the active ARAF cohort the comparison supplies,
not by a cell-cycle gate, since this cell has no mitotic handle on the
apical pool; outside that context the arm should be off.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_araf import active as araf
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_nherf2 import adaptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ser303Marking(Component):
    """A-Raf-dependent Ser303 marking of apical NHERF2, and the reset."""
    source = (
        "PMIDs 26310448 and 26251448: A-Raf is required for NHERF2 "
        "Ser303 phosphorylation in mitotic cells, and the mark moves "
        "apical NHERF2 into the cytosol and prevents stimulated NHE3 "
        "activation. Direction only; no rate is reported. Borrow the "
        "l10_araf 1/(U T) maximum per site at unit ATP with the same "
        "1 U saturation scale, one ATP per mark, and assume a 0.5/T "
        "effective reset for an unidentified phosphatase. The kinase "
        "is read, not consumed, so it keeps acting on MEK1 as well."
    )
    kinase: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reversal = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * atp * scaffold / (1 * U + scaffold),
                 per_cycle=[move(1, scaffold, marked), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=reversal * marked,
                  per_cycle=[move(1, marked, scaffold), form(1, pi)], publish_extent=True)


marked = cell.stock(cytosol, "nherf2_pser303", U)
parts: tuple[Component, ...] = (
    Ser303Marking(kinase=araf, scaffold=adaptor, marked=marked, atp=atp_c, adp=adp_c,
                  pi=phosphate_c).named("l12_araf_nherf2_ser303"),
    Access(pool=marked).named("l12_nherf2_pser303_access"),
)
# apical_nherf2 keeps its one policy in l12_nherf2 and the nucleotide and
# phosphate pools keep theirs. The marked scaffold counts toward the
# NHERF2 total and carries one phosphate until the reset.
# Compare NHE3 clusters, sodium-proton exchange and LPAR2-held scaffold
# across active ARAF at fixed calcium and NHERF2.
start: dict[Stock, Quantity] = {marked: 0 * U}
