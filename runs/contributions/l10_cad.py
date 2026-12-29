"""Human-GEM MAR04034. Feedback on channelled carbamoyl phosphate.

Keep the two ATP charges, bicarbonate and glutamine costs in l01_aspg,
where channelled product goes directly through aspartate transfer and
cyclization. UTP occupancy blocks this entry and retains the DHO domain
on free carbamoyl aspartate. Thus DHODH can still receive dihydroorotate
from pre-existing intermediates. Count bound UTP in nucleotide totals.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_aspg import cad, dho
from runs.contributions import l01_aspg as entry
from runs.contributions.l10_dusp7 import active as erk, atp_c, adp_c, phosphate_c
from runs.contributions.l05_cad import carbamoyl
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadFeedback(Component):
    source = (
        "doi:10.1038/35002111, mammalian CPS II inhibition by UTP before "
        "MAPK stimulation. Assume one ligand per CAD site, 1 U midpoint, "
        "1 T protected dwell. Assume unchanged DHO domain coefficients "
        "from l05_cad during occupancy."
    )
    sites: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    open_chain: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    inhibit = cycle(rate=association * sites * inhibitor,
                    per_cycle=[spend(1, sites), spend(1, inhibitor), form(1, held)])
    restore = cycle(rate=release * held,
                    per_cycle=[spend(1, held), form(1, sites), form(1, inhibitor)])
    close_ring = cycle(rate=activity * held * open_chain,
                       per_cycle=[move(1, open_chain, ring)], publish_extent=True)
    hydrolyze = cycle(rate=activity * held * ring,
                      per_cycle=[move(1, ring, open_chain)], publish_extent=True)


held = cell.stock(cytosol, "cad_utp_inhibited", U)
feedback = CadFeedback(sites=cad, inhibitor=utp, held=held, open_chain=carbamoyl, ring=dho)


class CadPhosphorylation(Component):
    source = (
        "OPM-P01133-P27708. EGF is upstream of ERK, not the kinase. "
        "doi:10.1038/35002111 and PMC8508918 support MAPK Thr456 "
        "relief of UTP inhibition. Assume permissive PRPP, free CAD "
        "as target and unchanged catalytic constants. Borrow MEK scale "
        "0.5/T at 1 U ERK2 and ATP. Assume effective phosphatase "
        "return 0.2/T with buffered water. During a short pulse only "
        "unmodified free sites turn over. Compare DHODH input at high "
        "UTP and fixed glutamine. Count free, UTP-bound and modified "
        "CAD and one phosphate per modified site."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    asp: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    open_chain: Stock = reads_amount(U)
    write = parameter(0.5 / (U * U * T), nonnegative=True)
    erase = parameter(0.2 / T, nonnegative=True)
    phosphorylate = cycle(rate=write * kinase * free * atp,
                          per_cycle=[move(1, free, modified), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=erase * modified, per_cycle=[move(1, modified, free), form(1, pi)])
    synthesize = cycle(
        rate=entry.entry.activity * modified * asp * carbon * gln * atp,
        per_cycle=[spend(1, asp), spend(1, carbon), spend(1, gln), spend(2, atp),
                   form(1, ring), form(1, glu), form(2, adp), form(2, pi)], publish_extent=True,
    )
    close_ring = cycle(rate=feedback.activity * modified * open_chain,
                       per_cycle=[move(1, open_chain, ring)])
    hydrolyze = cycle(rate=feedback.activity * modified * ring,
                      per_cycle=[move(1, ring, open_chain)])


modified = cell.stock(cytosol, "cad_phospho_thr456", U)
parts: tuple[Component, ...] = (
    CadPhosphorylation(kinase=erk, free=cad, modified=modified, atp=atp_c, adp=adp_c,
                       pi=phosphate_c, asp=entry.asp, carbon=entry.bicarbonate,
                       gln=entry.glutamine, glu=entry.glutamate, ring=dho, open_chain=carbamoyl),
    Access(pool=modified).named("cad_thr456_access"),
    feedback, Access(pool=cad).named("free_cad_access"),
    Access(pool=carbamoyl).named("carbamoyl_aspartate_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, modified: 0 * U}
