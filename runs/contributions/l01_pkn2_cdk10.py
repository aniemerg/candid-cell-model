"""Partition CDK10:Cyclin M into a basal-body accessible cohort.

PMID 27104747 reports PKN2 Thr121/Thr124 modification within its
RhoA-binding region and a role in RhoA stability. Test protection
through reversible capture of GTP-RhoA before GAP action and subsequent
GDP-selective KCTD13 disposal. Preferential capture by doubly marked
PKN2 is a hypothesis. No PKN2 substrate phosphorylation inferred.

Compare ETS2 tagging, Dia1 output and GDP-RhoA turnover at fixed
CDK10 assembly with and without export. Count one cyclin per kinase,
two ATP phosphates on competent PKN2 and one prenylated GTP-RhoA
in the complex. Hydrolysis requires prior release. l10_pkn2_akt also
draws unmarked PKN2, for PDPK1 marking of Thr816.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cdk10 import active, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class BasalTransfer(Component):
    source = (
        "Assume optional redistribution of intact active kinase with "
        "buffered transport. Export off for nuclear-only comparisons. "
        "Borrow ETS2 pooled two-transfer rate 0.5/T at unit ATP and "
        "substrate. Assume excess Mg and no early reversal."
    )
    nuclear: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    export = parameter(0 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    relocate = flow(source=nuclear, target=local, rate=export * nuclear)
    activate = cycle(rate=transfer * local * substrate * atp,
                     per_cycle=[move(1, substrate, marked), move(2, atp, adp)],
                     publish_extent=True)


class PknRetention(TransContact):
    source = "Assume one GTP-RhoA per PKN2 with 1/(U T) capture and 2 T residence."


local, substrate, marked, held = states = tuple(cell.stock(cytosol, label, U) for label in (
    "basal_cdk10_cyclin_m", "pkn2_unmarked", "pkn2_pt121_pt124", "bisphospho_pkn2_rhoa_gtp",
))
parts: tuple[Component, ...] = (
    BasalTransfer(nuclear=active, local=local, substrate=substrate, marked=marked,
                  atp=atp_c, adp=adp_c).named("pkn2_cdk10_basaltransfer"),
    PknRetention(receptor=marked, sites=signal, occupied=held),
    Access(pool=active).named("cdk10_export_access"),
    Access(pool=substrate).named("pkn2_unmarked_access"),
    degradation(local, 0.1 / T, source="Match nuclear CDK10 complex 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
