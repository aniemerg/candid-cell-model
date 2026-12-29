"""ASPM takes katanin rings into a pole complex that severs more readily.

UPB-O75449-Q8IZT6 (UniProtKB 2026_04, Q8IZT6 SUBUNIT). PMID 28436967
(Jiang 2017, Nat Cell Biol 19:480; crystal structure, reconstitution
with dynamic microtubules, human cell lines). The katanin p60
N-terminal and p80 C-terminal domains form a heterodimer that binds
conserved motifs in ASPM, so this is binding to the p60:p80 unit and
not only shared pole membership. The two depend on each other for
spindle pole localization and both regulate spindle flux. ASPM binds
along microtubules, recruits katanin and promotes katanin-mediated
severing of dynamic microtubules. ASPM alone tracks growing minus
ends and blocks their growth, which katanin enhances.

Either partner can limit the complex. Free ASPM and active KATNA1
rings of l01_katanin join reversibly, and only the joined form does
the assisted extraction below. A ring held by ASPM still works on
the same eligible lattice sites, gaps, repair and soluble tubulin as
free rings, so IFT74 loading, CAMSAP patch trimming by free rings and
the KATNAL1 route all see the shift.

ASPM is nuclear in interphase and reaches microtubules in mitosis.
The pulse is therefore an input for a mitotic cell and is absent by
default. Minus-end growth blocking is not modeled: the cell's free
minus ends belong to the interphase CAMSAP routes, not to poles.
Hepatocyte KATNA1 (1.3e5 copies, PMID 35579278 EV2 Table 3 row 2604)
is a whole-cell p60 total in a mostly non-dividing tissue. It sets no
ring amount.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_katanin import (
    active, adp_c, atp_c, gap, phosphate_c, polymer, positions, soluble,
)
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PoleSevering(Component):
    source = (
        "PMID 28436967, direction only. No affinity or severing rate is "
        "in the abstract. Assumed: one ASPM per ring as the accounting "
        "unit, although a ring offers up to six p60:p80 sites and ASPM "
        "has several motifs. Rings are taken to carry p80, as in "
        "l12_katnb1. Capture 1/(U T) and 2 T residence. Extraction by "
        "the complex at twice the l01_katanin ring value, with the same "
        "one effective ATP per dimer, whose molecular cost is unknown. "
        "The factor two stands for promoted severing and is replaceable."
    )
    scaffold: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    position: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(2 / (U * U * U * T), nonnegative=True)
    join = cycle(
        rate=binding * scaffold * ring,
        per_cycle=[spend(1, scaffold), spend(1, ring), form(1, complexed)],
        publish_extent=True,
    )
    part = cycle(
        rate=off * complexed,
        per_cycle=[spend(1, complexed), form(1, scaffold), form(1, ring)],
    )
    extract = cycle(
        rate=turnover * complexed * position * lattice * atp,
        per_cycle=[move(1, lattice, mobile), move(1, position, gap), move(1, atp, adp),
                   form(1, pi)],
        publish_extent=True,
    )


aspm = cell.stock(cytosol, "spindle_pole_aspm", U)
complexed = cell.stock(cytosol, "aspm_katna1_ring", U)
parts: tuple[Component, ...] = (
    PoleSevering(scaffold=aspm, ring=active, complexed=complexed, position=positions,
                 lattice=polymer, mobile=soluble, gap=gap, atp=atp_c, adp=adp_c,
                 pi=phosphate_c).named("l12b_aspm_katna1_pole_severing"),
    # Capture and retirement both draw on free ASPM. Rings, sites, polymer
    # and ATP keep the policies their modules publish.
    Access(pool=aspm).named("l12b_spindle_pole_aspm_access"),
    synthesis(aspm, 0 * U / T, source="Optional mitotic ASPM pulse."),
    degradation(aspm, 0.05 / T, source="Borrow the 20 T lifetime of active katanin rings."),
)
# Compare gaps, new ends and soluble tubulin at equal rings and eligible
# sites as ASPM varies, then at equal ASPM as rings vary. Count the
# complex in both the ASPM and ring totals. Held rings and held ASPM are
# not retired. Site and tubulin balances are those of l01_katanin.
start: dict[Stock, Quantity] = {aspm: 0 * U, complexed: 0 * U}
