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
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_aasdhppt as ppt, l02_fasn as fas
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AcetylArm(Component):
    source = (
        "PMID 18022563, borrow l06_aasdhppt CoA and Mg unit scales. "
        "Give free CoA priority. Only the residual 1/(1+CoA in U) "
        "of enzyme capacity may use acetyl-CoA with assumed 1 U half "
        "response. Keep the same arm denominator. Borrow l02_fasn "
        "completion at unit primer, assuming rapid transfer to KS."
    )
    enzyme: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    mg: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    extender: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    finish = parameter(1 / (14 * U * U * T), nonnegative=True)
    install = cycle(
        rate=turnover * enzyme * (1 * U) / (1 * U + coa) * acetyl / (1 * U + acetyl)
             * mg / (1.76 * U + mg) * single / (1 * U + 2 * apo + single),
        per_cycle=[move(1, single, primed), move(1, acetyl, pap)], publish_extent=True,
    )
    first_chain = cycle(
        rate=finish * primed * extender * reduced,
        per_cycle=[move(1, primed, active), spend(7, extender), move(14, reduced, oxidized),
                   form(7, coa), form(1, product), form(7, gas)], publish_extent=True,
    )


primed = cell.stock(cytosol, "first_acetyl_primed_fasn_dimer", U)
parts: tuple[Component, ...] = (
    Access(pool=ppt.single).named("fasn_second_arm_access"),
    AcetylArm(enzyme=ppt.enzyme, apo=fas.apo, single=ppt.single, primed=primed,
              active=fas.active, mg=ppt.mg_in, acetyl=fas.donor, pap=ppt.pap, coa=fas.coa,
              extender=fas.malonyl, reduced=fas.nadph, oxidized=fas.nadp,
              product=fas.palmitate, gas=fas.gas),
)
start: dict[Stock, Quantity] = {primed: 0 * U}
