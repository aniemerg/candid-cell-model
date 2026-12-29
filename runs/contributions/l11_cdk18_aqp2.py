"""Compare apical water delivery and CFTR tagging during a finite
internal AQP2 pulse with variable CDK18. Each state retains four channel
chains. Encounter and marked states also retain one STUB1. Committed retains one phosphate and one
tag package but no enzymes. Include encounters in CDK18 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dnaja2 import ligase, donor
from runs.contributions.l08_aqp2 import reserve
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WaterChannelSorting(Component):
    source = (
        "OmniPath Q07002-P41181 PMID 32164329 collecting duct "
        "CDK18-STUB1-PKA-AQP2 complex. Select STUB1-mediated kinase "
        "access and assume one S261 mark per tetramer biases sorting "
        "toward commitment. Assume PKA anchoring permissive. Existing "
        "S256 route competes for uncommitted tetramers. Use 1 T unit "
        "encounters and transfer as in AQP2 insertion and 2 T escape "
        "and pooled phosphatase delay. Buffer water. Stop at tagging "
        "with one precharged package like CHIP-dependent CFTR triage."
    )
    kinase: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    encounter: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    tagging = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * kinase * ligase * channel,
                 per_cycle=[move(1, channel, encounter), spend(1, ligase), spend(1, kinase)])
    leave = cycle(rate=escape * encounter,
                  per_cycle=[move(1, encounter, channel), form(1, ligase), form(1, kinase)])
    mark = cycle(rate=transfer * encounter * atp,
                 per_cycle=[move(1, encounter, marked), form(1, kinase), move(1, atp, adp)])
    rescue = cycle(rate=removal * marked,
                   per_cycle=[move(1, marked, channel), form(1, ligase), form(1, pi)])
    tag = cycle(rate=tagging * marked * package,
                per_cycle=[move(1, marked, committed), spend(1, package), form(1, ligase)],
                publish_extent=True)


kinase, encounter, marked, committed = (
    cell.stock(cytosol, name, U) for name in (
        "active_cdk18", "cdk18_stub1_aqp2", "stub1_aqp2_ps261", "committed_aqp2_ps261_ub",
    )
)
parts: tuple[Component, ...] = (
    WaterChannelSorting(kinase=kinase, ligase=ligase, channel=reserve, encounter=encounter,
                        marked=marked, committed=committed, package=donor, atp=atp_c, adp=adp_c, pi=phosphate_c),
    *(Access(pool=s).named("cdk18_aqp2_" + name) for s, name in (
        (kinase, "kinase"), (ligase, "ligase"), (reserve, "reserve"),
        (encounter, "encounter"), (marked, "marked"),
    )),
    synthesis(kinase, 0 * U / T, source="Optional active CDK18 pulse."),
    degradation(kinase, 0.05 / T, source="Borrow STUB1 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (kinase, encounter, marked, committed)}
