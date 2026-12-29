"""Conditional muscle M-band. Partition a small adenylate pulse out
of the bulk into local ATP and ADP. At equal CKM and local ADP demand
compare phosphocreatine use and bulk ATP availability for SERCA1 with
varying MYOM1. Count one occupied site per bound CK catalytic equivalent.
Total ATP plus ADP includes both locations. Creatines diffuse freely.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_ckm import active, MuscleCreatineBuffer
from runs.contributions.l10_creatine import creatine, phosphocreatine
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MyomesinRecruitment(Component):
    source = (
        "PMID 12972258, myomesin/MM-CK binding Kd 50-100 nM at pH 6.8. "
        "Borrow reversible binding only, no molarity mapping. Count "
        "effective site capacity in CK catalytic equivalents. Assume "
        "1 T capture at unit inputs, 5 T residence and protection while "
        "bound. Represent diffusion at fixed local adenylate total by "
        "symmetric exchange at unit encounter rate. No intrinsic rate "
        "gain. Local ADP pulse represents prior muscle work."
    )
    vacant: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    local_atp: Stock = reads_amount(U)
    local_adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    charged = share(local_atp, capacity=limit * local_atp, grant=proportional)
    depleted = share(local_adp, capacity=limit * local_adp, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    mix = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * vacant * enzyme, per_cycle=[move(1, enzyme, occupied), spend(1, vacant)])
    detach = cycle(rate=release * occupied, per_cycle=[move(1, occupied, enzyme), form(1, vacant)])
    supply = cycle(rate=mix * atp * local_adp, per_cycle=[move(1, atp, local_atp), move(1, local_adp, adp)])
    return_atp = cycle(rate=mix * local_atp * adp,
                       per_cycle=[move(1, local_atp, atp), move(1, adp, local_adp)], publish_extent=True)


vacant, occupied, local_atp, local_adp = (
    cell.stock(cytosol, name, U) for name in (
        "myom1_ck_capacity", "myom1_bound_ck_sites", "m_band_atp", "m_band_adp",
    )
)
parts: tuple[Component, ...] = (
    MyomesinRecruitment(vacant=vacant, enzyme=active, occupied=occupied, atp=atp_c,
                        adp=adp_c, local_atp=local_atp, local_adp=local_adp),
    MuscleCreatineBuffer(sites=occupied, free=creatine, charged=phosphocreatine,
                         atp=local_atp, adp=local_adp).named("m_band_ckm"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, occupied, local_atp, local_adp)}
