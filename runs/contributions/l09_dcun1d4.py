"""Q92564, PMIDs 23201271 and 26906416. Select nuclear
DCUN1D4 and CUL4B-RBX1 from the reported cullin interaction range.
Replace l09_crbn ongoing CUL4A/B supply with precursor, retaining
the initial active cohort. Count NEDD8 on both newly activated scaffolds
and its downstream assemblies until retirement. Compare DDB1
allocation and SCF activation at matched acetylated UBE2M supply.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_crbn import cul4a, cul4b
from runs.contributions.l09_dcun1d5 import DCNRecruitment
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2m import loaded, free
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CulFourActivation(DCNRecruitment):
    source = (
        "Borrow DCUN1D5 rapid E2 exchange and nuclear rates. "
        "One DCUN1D4 per CUL4B, 1 T unit encounter and residence, "
        "1/T assisted versus 0.25/T basal transfer at unit charged "
        "UBE2M. Retain NEDD8 and release uncharged E2."
    )


# R-HSA-8952638. Assume the two nuclear CRL4 paralogs share the
# per-site kinetics of CulFourActivation, one NEDD8 per RBX1-bound
# scaffold before DDB1 capture. Keep both initial 1 U active pools.
precursor_a = cell.stock(nucleus, "unneddylated_cul4a_rbx1", U)
held_a = cell.stock(nucleus, "dcun1d4_cul4a_rbx1", U)
precursor = cell.stock(nucleus, "unneddylated_cul4b_rbx1", U)
factor = cell.stock(nucleus, "available_dcun1d4", U)
held = cell.stock(nucleus, "dcun1d4_cul4b_rbx1", U)
parts: tuple[Component, ...] = (
    CulFourActivation(inactive=precursor_a, active=cul4a, factor=factor, recruited=held_a,
                      loaded=loaded, free=free).named("activate_cul4a"),
    Access(pool=precursor_a).named("cul4a_precursor_access"),
    Access(pool=held_a).named("dcun1d4_cul4a_held_access"),
    synthesis(precursor_a, 0.1 * U / T, source="Redirect former preactivated CUL4A input."),
    CulFourActivation(inactive=precursor, active=cul4b, factor=factor, recruited=held,
                      loaded=loaded, free=free),
    Access(pool=precursor).named("cul4b_precursor_access"),
    Access(pool=factor).named("dcun1d4_access"),
    Access(pool=held).named("dcun1d4_held_access"),
    synthesis(precursor, 0.1 * U / T, source="Redirect former preactivated CUL4B input."),
    synthesis(factor, 0.1 * U / T, source="Borrow DCUN1D5 supply for matched nuclear comparison."),
    degradation(factor, 0.1 / T, source="Assume same 10 T idle lifetime as DCUN1D5."),
)
start: dict[Stock, Quantity] = {precursor_a: 0 * U, held_a: 0 * U, precursor: 0 * U, factor: 1 * U, held: 0 * U}
