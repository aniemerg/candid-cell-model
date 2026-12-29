"""Q9NRN7 RHEA:46564, PMID 12815048. Restrict acetyl-CoA
transfer to the second arm of a human FASN dimer. Keep the first
loading reaction in l06_aasdhppt. Assume the acetyl thioester can
prime one chain before both holo arms enter ordinary turnover.
No duplicate acetyl debit. Seven CoA released from malonyl, one
phosphopantetheine retained and one PAP released at installation.

Compare BPNT1 and ACSL1 input at fixed acetyl supply as free CoA
varies. Include the primed dimer in FASN and acetyl balances. The
primed state awaits substrates, with turnover after first synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l06_aasdhppt as ppt, l02_fasn as fas
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AcetylArm(Component):
    source = (
        "PMID 18022563, borrow l06_aasdhppt CoA and Mg unit scales. "
        "Give free CoA priority. Only the residual 1/(1+CoA in U) "
        "of enzyme capacity may use acetyl-CoA with assumed 1 U half "
        "response. Keep the same arm denominator."
    )
    enzyme: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    mg: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    install = cycle(
        rate=turnover * enzyme * (1 * U) / (1 * U + coa) * acetyl / (1 * U + acetyl)
             * mg / (1.76 * U + mg) * single / (1 * U + 2 * apo + single),
        per_cycle=[move(1, single, primed), move(1, acetyl, pap)], publish_extent=True,
    )


class FirstChainRound(Component):
    source = (
        "Human-GEM MAR02152 and MAR02156. Human FASN structural study "
        "doi:10.1038/s41586-025-08782-w Fig 1. Transfer acyl from ACP "
        "to KS, reload that ACP from malonyl-CoA, condense and resolve "
        "both NADPH reductions separated by dehydration. No soluble ACP. "
        "Assume 3/T per step at unit inputs so 42 steps take mean 14 T "
        "under buffered unit substrates, matching prior first-chain scale. "
        "Free FASN and the separate TE2 cohort retain their own routes."
    )
    prior: Stock = reads_amount(U)
    ks: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    saturated: Stock = reads_amount(U)
    malonyl: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    to_ks = parameter(3 / T, nonnegative=True)
    internal = parameter(3 / T, nonnegative=True)
    loading = parameter(3 / (U * T), nonnegative=True)
    reduction = parameter(3 / (U * T), nonnegative=True)
    pass_to_ks = flow(source=prior, target=ks, rate=to_ks * prior)
    reload = cycle(rate=loading * ks * malonyl,
                   per_cycle=[move(1, ks, loaded), move(1, malonyl, coa)], publish_extent=True)
    condense = cycle(rate=internal * loaded,
                     per_cycle=[move(1, loaded, keto), form(1, gas)], publish_extent=True)
    reduce_keto = cycle(rate=reduction * keto * reduced,
                        per_cycle=[move(1, keto, hydroxy), move(1, reduced, oxidized)])
    dehydrate = flow(source=hydroxy, target=trans, rate=internal * hydroxy)
    reduce_enoyl = cycle(rate=reduction * trans * reduced,
                         per_cycle=[move(1, trans, saturated), move(1, reduced, oxidized)])


class FirstPalmitateRelease(Component):
    source = (
        "Assume 1 T thioesterase residence as for l05_fasn_c14. "
        "Buffer protons and water throughout. Release both holo arms "
        "as one dimer after one chain, assuming a quiescent partner."
    )
    occupied: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    release = cycle(rate=turnover * occupied,
                    per_cycle=[move(1, occupied, active), form(1, acid)], publish_extent=True)


primed = cell.stock(cytosol, "first_acetyl_primed_fasn_dimer", U)
parts: tuple[Component, ...] = (
    Access(pool=ppt.single).named("fasn_second_arm_access"),
    AcetylArm(enzyme=ppt.enzyme, apo=fas.apo, single=ppt.single, primed=primed,
              mg=ppt.mg_in, acetyl=fas.donor, pap=ppt.pap, coa=fas.coa),
)
start: dict[Stock, Quantity] = {primed: 0 * U}
# Sum all occupied forms once per dimer. Before condensation the
# loaded state holds n-2 acyl carbons plus three on malonyl-ACP.
# Each complete first chain uses 7 malonyl and 14 NADPH, releasing
# 7 CO2. Vary NADPH at matched donor to compare C6 keto retention
# with palmitate delivery to ACSL1.
prior = primed
for n in range(4, 17, 2):
    ks, loaded, keto, hydroxy, trans, saturated = states = tuple(
        cell.stock(cytosol, "first_fasn_" + key, U) for key in (
            f"c{n-2}_ks", f"c{n-2}_ks_malonyl_acp", f"c{n}_oxo3_acp",
            f"c{n}_3r_hydroxy_acp", f"c{n}_trans2_acp", f"c{n}_acp",
        )
    )
    parts += (
        FirstChainRound(prior=prior, ks=ks, loaded=loaded, keto=keto, hydroxy=hydroxy,
                        trans=trans, saturated=saturated, malonyl=fas.malonyl, coa=fas.coa,
                        gas=fas.gas, reduced=fas.nadph, oxidized=fas.nadp).named(f"first_fasn_c{n}"),
    )
    start.update({s: 0 * U for s in states})
    prior = saturated
palmitoyl = prior
parts += (FirstPalmitateRelease(occupied=palmitoyl, active=fas.active, acid=fas.palmitate),)
