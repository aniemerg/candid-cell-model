"""Q15813 and human tubulin chaperone structures including PDB
9M1I support TBCD:ARL2:beta, TBCE-assisted pairing, a TBCC clamp
and coupled hydrolysis. Replace part of the l12_tubulin_cct.sites
pulse by the same amount of D:ARL2-GDP plus separately resolved E
and C. Match residual background supply between arms. Compare TBCA
release, trapped beta and IFT74 supply when E is limiting.

Each intermediate retains D and ARL2, with beta-GTP from capture
through clamping. The last two retain E and alpha-GTP. Only the
clamp retains C. Completion returns D:ARL2-GDP and one alpha-GTP,
beta-GDP dimer for l01_tbcd exchange with two released phosphates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l01_tbca as a, l01_tbcb as b
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CofactorClamp(Component):
    source = (
        "Assume ARL2 loading before beta transfer, then cooperative "
        "TBCE and TBCB-alpha handoff. Borrow 1 T encounters at unit "
        "partners and 2 T beta transfer from l01_tbcb and l01_tbcd. "
        "Lump clamp hydrolysis and release into one 1 T delay. "
        "Buffer water and omit reverse disassembly."
    )
    core: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    carrier_a: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    carrier_b: Stock = reads_amount(U)
    e: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    clamp: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(0.5 / (U * T), nonnegative=True)
    load = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    charge = cycle(rate=on * core * donor,
                   per_cycle=[move(1, core, charged), move(1, donor, spent)])
    capture = cycle(rate=handoff * charged * beta,
                    per_cycle=[move(1, charged, waiting), move(1, beta, carrier_a)])
    pair = cycle(rate=load * e * waiting * alpha,
                 per_cycle=[move(1, waiting, paired), spend(1, e), move(1, alpha, carrier_b)])
    close = cycle(rate=on * paired * c, per_cycle=[move(1, paired, clamp), spend(1, c)])
    mature = cycle(rate=release * clamp,
                   per_cycle=[move(1, clamp, core), form(1, e), form(1, c),
                              form(1, dimer), form(2, pi)], publish_extent=True)


core, charged, waiting, e, paired, c, clamp = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "tbcd_arl2_gdp", "tbcd_arl2_gtp", "tbcd_arl2_beta", "free_tbce",
        "tbcd_arl2_tbce_tubulins", "free_tbcc", "tbcd_arl2_tbce_tbcc_tubulins",
    )
)
parts: tuple[Component, ...] = (
    CofactorClamp(core=core, charged=charged, donor=gtp, spent=gdp, beta=a.held, carrier_a=a.tbca,
                  waiting=waiting, alpha=b.held, carrier_b=b.tbcb, e=e, paired=paired, c=c,
                  clamp=clamp, dimer=b.resting, pi=phosphate_c),
    Access(pool=a.held).named("tbca_handoff_access"),
    Access(pool=e).named("tbce_free_access"),
    synthesis(e, 0 * U / T, source="Optional resolved TBCE supply."),
    degradation(e, 0.05 / T, source="Borrow pooled folding cofactor mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# TBCE (UniProt Q15813, GO:0051087) supplies the cytosol pool read by CofactorClamp.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "TBCE", e, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
