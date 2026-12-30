"""Q9HAP2. Stoltzman et al., PNAS 2008, glucose-regulated
MondoA:MLX occupancy of TXNIP. Model G6P-sensitive recruitment
as a proxy for trafficking and promoter activation. Only the
nuclear-available cohort is counted. Wu et al., Mol Cell 2013
PII S1097276513000993 support TXNIP-dependent GLUT1 endocytosis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mlx import mlx, TandemAllotment
from runs.contributions.l04_mlxipl import CarbohydrateResponse
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l08_glut1 import carrier
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_agl import g6p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MondoPair(Component):
    source = "Assume unit MLX association and 2 T residence matching ChREBP."
    factor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=on * factor * partner,
                 per_cycle=[spend(1, factor), spend(1, partner), form(1, paired)])
    release = cycle(rate=off * paired,
                    per_cycle=[spend(1, paired), form(1, factor), form(1, partner)])


class TxnipResponse(CarbohydrateResponse):
    source = "Assume tandem occupancy as in SLC2A5 and 1 U G6P activation midpoint."


class GlucoseCurb(Component):
    source = (
        "Assume rapid adaptor return and permissive endocytic machinery. "
        "At unit TXNIP double basal GLUT1 surface exit. Hold cargo "
        "internally during this pulse. No direct transporter inhibition."
    )
    adaptor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    capture = parameter(0.1 / (U * T), nonnegative=True)
    remove = flow(source=surface, target=internal, rate=capture * adaptor * surface, publish_total=True)


factor, pair, unit, site, bound = (
    cell.stock(nucleus, name, U) for name in (
        "free_mondoa", "mondoa_mlx", "paired_mondoa_mlx", "txnip_promoter", "txnip_mondoa_mlx",
    )
)
message, engaged, inactive, protein, internal = (
    cell.stock(cytosol, name, U) for name in (
        "txnip_mrna", "txnip_ribosomes", "txnip_inactive", "active_txnip", "txnip_internalized_glut1",
    )
)
parts: tuple[Component, ...] = (
    MondoPair(factor=factor, partner=mlx, paired=pair),
    Access(pool=mlx).named("mlx_gamma_partner_access"),
    Access(pool=pair).named("mondoa_pair_access"),
    Access(pool=unit).named("mondoa_tandem_access"),
    TandemAllotment(dimer=pair, unit=unit).named("mondoa_tandem"),
    TxnipResponse(factor=unit, site=site, bound=bound, sugar=g6p),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("txnip_transcription"),
    tr.MessageDecay(message=message, inactive=inactive).named("txnip_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_txnip"),
    degradation(protein, 0.1 / T, source="Borrow illustrative GLUT1 residence without explicit AMPK regulation."),
    GlucoseCurb(adaptor=protein, surface=carrier, internal=internal),
)
# At fixed G6P and MLX vary MondoA. Compare GLUT5 transcript and
# GLUT1 surface transport. Two MLX per unit or occupied promoter.
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, pair, unit, bound, message, engaged, inactive, protein, internal)}
start[site] = 0.01 * U

parts = (*parts, *shared_draws(factor))
