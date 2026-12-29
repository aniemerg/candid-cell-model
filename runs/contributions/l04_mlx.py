"""Q9UH92 and Nucleic Acids Res 35:35 (2007). Borrow the
two-heterodimer model of tandem carbohydrate response element
occupancy for the existing SLC2A5 cohort. Interpret one competent
regulatory unit as two matched heterodimers, without inferring a
stable tetramer in solution. Assume nuclear-available MLX gamma
and competent ChREBP, leaving trafficking outside this pulse.

At matched cytosolic fructose and ChREBP vary MLX gamma for GLUT5
delivery. Count one of each partner per dimer and two of each per
competent or promoter-bound unit. Site exchange remains unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_mlxipl as locus
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class TandemAllotment(Component):
    source = "Assume two dimers allocated in 1 T at 2 U and 2 T reservation like promoter residence."
    dimer: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    allocate = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    reserve = cycle(rate=allocate * dimer * dimer, per_cycle=[spend(2, dimer), form(1, unit)])
    return_pair = cycle(rate=release * unit, per_cycle=[spend(1, unit), form(2, dimer)])


mlx, chrebp, dimer = (
    cell.stock(nucleus, key, U) for key in ("available_mlx_gamma", "free_mlxipl", "mlx_gamma_chrebp")
)
parts: tuple[Component, ...] = (
    # Match MNT:MAX unit capture and 2 T residence.
    CapPartner(cap=mlx, partner=chrebp, occupied=dimer, association=1 / (U * T)).named("mlx_chrebp"),
    # available_mlx_gamma is spent by this pairing, by the MLXIP pairing of
    # l03_mlxip and by the MXD4 and MNT pairings of l04b_mxd4_mlx and
    # l04b_mnt_mlx. Its one proportional access policy is the
    # mlx_gamma_partner_access of l03_mlxip; none is added here.
    Access(pool=dimer).named("mlx_dimer_access"),
    Access(pool=locus.factor).named("mlx_tandem_access"),
    TandemAllotment(dimer=dimer, unit=locus.factor),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mlx, chrebp, dimer)}
