"""At fixed ligand excess compare receptor reuse with and without PTP1B.

Follow repeated l06_insr capture and retained GLUT4 release. Include
reset complexes in receptor and ligand totals, and dissociated insulin
in the latter. Release one Pi per modeled receptor mark.

Ligand separation and return now read recycling endosome acid, so the
V-ATPase of l09_atp6v0e1 and the NHE6 and NHE9 leaks set how fast a
reset receptor is reused. The acid link is implemented without
execution and has not been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_insr import internal, receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_nhe6 import protons
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ReceptorReset(Component):
    source = (
        "P18031 RHEA:10684. PMID 14722096 HEK293 perinuclear endosome "
        "PTP1B-INSR interaction. PMID 3884607 adipocyte receptor uptake "
        "half-time 2.7 min and efficient recycling. Assume ER contact "
        "permits removal of one representative phosphate, then ligand "
        "separation on return. This ordering is illustrative. Match "
        "l06_insr unit-input uptake timescale at each step. No mapping "
        "from minutes to T. Buffer water. R-HSA-74723 endosome "
        "acidification by the V-ATPase. PMID 8682206: an ATP-dependent "
        "proton pump takes endosomes from about pH 7 to 5 and so "
        "modulates receptor-ligand interactions. PMID 3061785 and "
        "PMID 9793760 endosomal insulin degradation after uptake. "
        "The earlier 1/T return buffered endosomal pH. Keep it as "
        "the limit at ample recycling endosome acid and assume a "
        "0.2 fraction without acid and a 1 U exchangeable proton "
        "midpoint. Acid is read and not consumed, since ligand "
        "release moves no counted protons. No pH inferred."
    )
    enzyme: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    # PMID 11579209 insulin receptor substrate. Assume half residual
    # activity after AKT phosphorylation for this receptor only.
    residual = parameter(0.5, within=(0, 1))
    recycling = parameter(1 / T, nonnegative=True)
    neutral = parameter(0.2, within=(0, 1))
    midpoint = parameter(1 * U, within=(0.001, 1000))
    remove = cycle(rate=activity * (enzyme + residual * inhibited) * marked,
                   per_cycle=[move(1, marked, reset), form(1, pi)], publish_extent=True)
    reuse = cycle(rate=recycling * reset * (neutral + (1 - neutral) * acid / (midpoint + acid)),
                  per_cycle=[move(1, reset, surface), form(1, retained)], publish_extent=True)


active = cell.stock(cytosol, "er_active_ptpn1", U)
inhibited = cell.stock(cytosol, "er_ptpn1_ps50", U)
reset = cell.stock(cytosol, "internalized_dephosphorylated_insr", U)
retained = cell.stock(cytosol, "endosomal_insulin_equivalents", U)
route = ReceptorReset(enzyme=active, inhibited=inhibited, marked=internal, reset=reset, surface=receptor,
                      retained=retained, pi=phosphate_c, acid=protons)
loss = degradation(active, 0.1 / T, source="Borrow PTPRF assumed 10 T lifetime.")
# l04_ptpn1_mecp2 supplies this pool through translation.
# Set the starting amount for an optional pulse in the receptor comparison.
# l02_ptpn1_bcar1 docks the same phosphatase on p130Cas.
parts: tuple[Component, ...] = (route, loss,
                               Access(pool=active).named("er_active_ptpn1_access"))
start: dict[Stock, Quantity] = {active: 0 * U, inhibited: 0 * U, reset: 0 * U, retained: 0 * U}
