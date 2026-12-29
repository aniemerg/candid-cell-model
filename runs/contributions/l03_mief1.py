"""Q9NQG6, PMID 24515348 and PMC4066849. Full-length
MIEF1 (MiD51) recruits DRP1 at the outer membrane even in
the absence of ADP. Resolve the ADP-dependent increment only.
Track GDP as an alternative ligand without assigning activation
to that state. Distinct from the matrix MIEF1 microprotein.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mff import RecruitDrp, drp1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MidDocking(RecruitDrp):
    source = (
        "Count one MiD51 site per DRP1 equivalent, without "
        "fixing oligomer size. Borrow MFF capture and release. "
        "Select docking before nucleotide binding and assume "
        "release from the empty state. Closed receptor pulse."
    )


class MidLigand(Component):
    source = (
        "PMC4066849 truncated receptor MANT-ADP and MANT-GDP "
        "Kd 0.5 and 8 micromolar. Borrow only the 16-fold "
        "ratio for native nucleotides, with equal unit on rates "
        "and illustrative 0.1 U ADP midpoint."
    )
    empty: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=on * empty * ligand,
                 per_cycle=[move(1, empty, occupied), spend(1, ligand)], publish_extent=True)
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, empty), form(1, ligand)], publish_extent=True)


class RecruitedHydrolysis(Component):
    source = (
        "Assume assembly permissive on the ADP-bound fraction. "
        "Borrow the ARMC10 1/T ceiling and unit GTP midpoint. "
        "Buffer water, Mg and protons. No fixed scission yield."
    )
    recruited: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    turn = cycle(rate=k * recruited * donor / (1 * U + donor),
                 per_cycle=[move(1, donor, spent), form(1, pi)], publish_extent=True)


free, docked, adp_bound, gdp_bound = (
    cell.stock(cytosol, name, U) for name in (
        "outer_membrane_mief1", "mid51_drp1", "mid51_adp_drp1", "mid51_gdp_drp1",
    )
)
parts: tuple[Component, ...] = (
    MidDocking(receptor=free, soluble=drp1, bound=docked),
    Access(pool=drp1).named("soluble_drp1_access"),
    Access(pool=docked).named("mid51_docked_access"),
    MidLigand(empty=docked, ligand=adp_c, occupied=adp_bound).named("mid51_adp"),
    MidLigand(empty=docked, ligand=gdp, occupied=gdp_bound, off=1.6 / T).named("mid51_gdp"),
    RecruitedHydrolysis(recruited=adp_bound, donor=gtp, spent=gdp, pi=phosphate_c),
)
# At equal MFF vary MiD51 and compare soluble DRP1 and MFF
# recruitment. Each occupied site retains one DRP1 and one
# nucleotide. Each GTP hydrolyzed adds one GDP and one Pi.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, docked, adp_bound, gdp_bound)}
