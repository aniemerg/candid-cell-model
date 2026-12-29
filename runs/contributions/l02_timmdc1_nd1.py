"""Q9NPL8 TIMMDC1. Which new subunit waits on the chaperone pool?

PMID 24191001 (NDUFA11-suppressed human cells) finds C3orf1/TIMMDC1,
a hydrophobic inner membrane protein, on the 550 and 815 kDa
membrane-arm subcomplexes that accumulate. Complexome profiling
(PMID 27720676) places it with ND1 and the Q module from their first
joined intermediate until the last assembly step. PMC3412381 shows
unassembled new ND1 is short lived and rescued by AFG3L2 depletion.

Client: new MT-ND1 before Q-module joining. Held ND1 leaves the
AFG3L2-exposed pool of l03_mtnd1 and joins the same SDMA85 Q module
and complementary set as the unaided route of l03_ndufs2, which is
kept because residual assembly is reported without single factors.
Joined sets then need NDUFA9 (l03_ndufa9) as on the unaided route.
After joining, the factor stays on later intermediates and returns
after a lumped delay, so heavy assembly traffic lowers free factor.

Primary hepatocytes hold 1.12e5 total TIMMDC1 copies per cell
(PMID 35579278, estimated median of 3). That total spans free and
intermediate-bound protein in often polyploid cells and assigns no
free fraction, so it is not converted to U. Start 1 U free as for
NDUFAF6. Vary free factor at equal ND1 translation and compare
retired ND1 with joined sets. Count ND1 across new, held, retired
and joined forms, and TIMMDC1 across free, held and retained forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_ndufs2 import loose, marked, rest
from runs.contributions.l03_trmt61b import nd1_protein
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Nd1Chaperoning(Component):
    source = (
        "Assumed rates, none measured. Borrow 1/(U T) capture and "
        "2 T unproductive residence from NDUFAF6 recruitment and the "
        "1/(U U T) joining constant of the unaided l03_ndufs2 route, "
        "so the factor protects ND1 without speeding the join itself. "
        "Protection from AFG3L2 while held is assumed complete. "
        "Lump ND2, ND4, ND5 and N module additions before factor "
        "release into one 4 T mean delay. MCIA partners permissive."
    )
    chaperone: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    joining = parameter(1 / (U * U * T), nonnegative=True)
    departure = parameter(0.25 / T, nonnegative=True)
    hold = cycle(rate=capture * chaperone * client,
                 per_cycle=[move(1, client, held), spend(1, chaperone)])
    drop = cycle(rate=off * held,
                 per_cycle=[move(1, held, client), form(1, chaperone)])
    join = cycle(
        rate=joining * held * module * rest,
        per_cycle=[spend(1, held), spend(1, module), spend(1, rest),
                   form(1, product), form(1, retained)],
        publish_extent=True,
    )
    depart = flow(source=retained, target=chaperone, rate=departure * retained)


free, held, retained = states = tuple(cell.stock(matrix, name, U) for name in (
    "free_timmdc1", "timmdc1_new_nd1", "timmdc1_on_complex_i_intermediates",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("l02_timmdc1_access"),
    Access(pool=held).named("l02_timmdc1_nd1_access"),
    Nd1Chaperoning(chaperone=free, client=nd1_protein, held=held, module=marked,
                   rest=rest, product=loose, retained=retained).named("l02_timmdc1_nd1"),
    synthesis(free, 0.05 * U / T, source="Assume inner membrane insertion balancing loss at 1 U."),
    degradation(free, 0.05 / T, source="Borrow NDUFAF7 20 T mean life for the free factor only."),
)
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U, retained: 0 * U}
