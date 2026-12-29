"""LRPPRC:SLIRP protects the existing delivery cohort in the matrix.

Reactome R-HSA-9837034 binding is owned by l12_lrpprc. PMID 22661577
(HeLa cells) supports suppression of PNPase/SUV3-mediated decay.
Extend the original short-pulse approximation to allow loss while free.
One U tracks a whole message equivalent even after fragmentation.
Free + loaded + degraded is constant for this closed cohort. Less
loaded carrier reduces the initiation term already read by MRPS10.

CPX-2842 mitochondrial degradosome (Complex Portal human table line
2419, ECO:0000353): two SUPV3L1 Q8IYB8 and three PNPT1 Q8TCS8. PMID
19509288 reconstituted the human 330 kDa heteropentamer, which
degrades duplex RNA 3' to 5' only when both partners are present.
PMID 30301808. The active unit is now assembled here from a free
PNPT1 trimer and a free SUPV3L1 dimer, each with its own supply and
loss, so the scarcer partner limits the unit that GRSF1, the FASTK
family and duplex processing all read or occupy. Units engaged on RNA
in those files cannot dissociate until released. Most cellular PNPT1
is reported in the intermembrane space, so the matrix trimer supply
absorbs that retained fraction and import.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, spend, parameter, proportional, reads_amount, share
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_lrpprc import message
from runs.contributions.l10_exchange import adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixDecay(Component):
    source = (
        "PMID 22661577. Assume complete protection during occupancy. "
        "At 1 U active matrix complex and 1 U Pi allow a 20 T mean free lifetime, "
        "slow against 1/T delivery at unit SSU. Q8TCS8 RHEA:22096. "
        "Assume a free polyadenylated cohort committed to decay on "
        "the first terminal A removal. Count the remaining body as "
        "a retired template. No unwinding for an accessible single "
        "strand. Assume 1 U phosphate midpoint. Cap combined loading and removal at twice the "
        "unit-carrier loading hazard."
    )
    enzyme: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    clearance = parameter(0.1 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(exposed, capacity=ceiling * exposed, grant=proportional)
    digest = cycle(
        rate=clearance * enzyme * exposed * pi / (1 * U + pi),
        per_cycle=[spend(1, exposed), spend(1, pi), form(1, fragments), form(1, adp)],
        publish_extent=True,
    )


class DegradosomeAssembly(Component):
    source = (
        "PMID 19509288, 2:3 heteropentamer. Assumed exchange: unit free "
        "partners hold 1 U assembled, with a mean 10 T residence. The "
        "association order and any partner-free intermediates are not "
        "resolved. Free partners alone carry no decay activity here, "
        "which understates PNPT1 on single strands."
    )
    trimer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    join = parameter(0.1 / (U * T), nonnegative=True)
    part = parameter(0.1 / T, nonnegative=True)
    assemble = cycle(rate=join * trimer * dimer,
                     per_cycle=[spend(1, trimer), spend(1, dimer), form(1, unit)], publish_extent=True)
    separate = cycle(rate=part * unit,
                     per_cycle=[spend(1, unit), form(1, trimer), form(1, dimer)])


enzyme = cell.stock(matrix, "active_pnpt1_supv3l1", U)
trimer = cell.stock(matrix, "free_pnpt1_trimer", U)
dimer = cell.stock(matrix, "free_supv3l1_dimer", U)
fragments = cell.stock(matrix, "degraded_matrix_template_equivalents", U)
decay = MatrixDecay(enzyme=enzyme, exposed=message, fragments=fragments, pi=phosphate, adp=adp_m)
# Human hepatocyte PNPT1 half-lives 133.781 and 130.68 h (PMID
# 29449567 Data 2 row 3498), non-dividing cells, gene level, pooling
# compartments. Use the mean at the l03_slc25a13 clock of 10 min/T for
# the free trimer. No SUPV3L1 value was supplied, so its dimer borrows
# the same coefficient. Loss acts on free partners only. This replaces
# a lumped supply and a borrowed 20 T loss on the assembled unit. Each
# retired RNA here provides one ADP for matrix ATP synthesis.
loss = 0.693147 / (132.2305 * 6 * T)
parts: tuple[Component, ...] = (
    decay,
    DegradosomeAssembly(trimer=trimer, dimer=dimer, unit=enzyme).named("l03_degradosome_assembly"),
    Access(pool=trimer).named("free_pnpt1_trimer_access"),
    Access(pool=dimer).named("free_supv3l1_dimer_access"),
    *(process for partner in (trimer, dimer) for process in (
        synthesis(partner, loss * (1 * U), source="Balance unit free partner. No Translation makes it."),
        degradation(partner, loss, source="Hepatocyte PNPT1 half-life proxy above."),
    )),
)
# Lower either partner supply and compare the assembled unit, message
# decay and GRSF1 or FASTK routes. PNPT1 total is trimer plus unit plus
# units engaged on RNA elsewhere, and likewise for SUPV3L1.
start: dict[Stock, Quantity] = {enzyme: 1 * U, trimer: 1 * U, dimer: 1 * U, fragments: 0 * U}
