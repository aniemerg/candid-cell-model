"""PTGES3 (p23) holds part of the HSP90 dimer pool in its closed,
nucleotide-bound state. The queue's event, dissociation of the
cytosolic HSF1:HSP90:HDAC6:PTGES3 sensor on aggregate sensing, is
already implemented in l09_hsf1, which cites the same PMID 17785525
and releases HSF1 and HDAC6-bound cargo. The one listed subunit it
leaves out is PTGES3, added here as its own step.

The pool depleted is the free HSP90AA1 dimer (l12_fkbp8). Holding it
lowers what is left for the HSF1 aggregate sensor, FKBP8 loading, the
CDC37 client route, eNOS coupling and the other HSP90 users, so more
PTGES3 means less HSF1 released per aggregate pulse. On release both
the dimer and PTGES3 return and can bind again. Count one HSP90 dimer
and one PTGES3 per held unit, in both totals.

At matched HSP90 supply vary PTGES3 and compare free dimer, loaded
FKBP8 dimers, HSF1 sensor and released HSF1, and the ATP debited.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ClosedStateCapture(Component):
    source = (
        "PMID 9407065 (Sullivan 1997) and PMID 16625188 (Ali 2006, "
        "crystal structure of the closed yeast Hsp90-Sba1/p23 complex "
        "with AMP-PNP) support nucleotide-dependent p23 binding to the "
        "closed HSP90 dimer, as recalled and not re-read here. PMID "
        "17785525 lists PTGES3 in the cytosolic HSF1 sensor. No human "
        "affinity or rate is taken from these. Assumed: one PTGES3 per "
        "dimer against the two FKBP8 sites, 1/(U U T) capture needing "
        "one ATP, 2 T residence from the borrowed contact scale, and "
        "one hydrolysis on release, since p23 slows the HSP90 ATPase "
        "rather than stopping it. The free dimer of this cell carries "
        "no resolved nucleotide state, so the closed state is "
        "represented by the held form alone. Mg and protons buffered. "
        "The reported prostaglandin E synthase activity of PTGES3 is "
        "left out, not set to zero."
    )
    ligand: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    close = cycle(rate=capture * ligand * dimer * atp,
                  per_cycle=[spend(1, ligand), move(1, dimer, held), spend(1, atp)],
                  publish_extent=True)
    reopen = cycle(rate=release * held,
                   per_cycle=[move(1, held, dimer), form(1, ligand), form(1, adp), form(1, pi)],
                   publish_extent=True)


# Owned here: free PTGES3 and the held dimer. The HSP90AA1 dimer keeps
# its owner (l12_fkbp8) and its one policy (the `vacant` share there);
# ATP, ADP and phosphate keep theirs in l10_exchange and l10_nak.
ligand = cell.stock(cytosol, "free_ptges3", U)
held = cell.stock(cytosol, "hsp90aa1_dimer_ptges3", U)
parts: tuple[Component, ...] = (
    ClosedStateCapture(ligand=ligand, dimer=empty, held=held, atp=atp_c, adp=adp_c,
                       pi=phosphate_c).named("l06_ptges3_closed_state_capture"),
    Access(pool=ligand).named("l06_ptges3_free_access"),
    synthesis(ligand, 0 * U / T, source="Optional PTGES3 supply. No Translation makes it yet."),
    degradation(ligand, 0.05 / T, source="Assume 20 T free lifetime. Held form protected."),
)
start: dict[Stock, Quantity] = {ligand: 0 * U, held: 0 * U}
