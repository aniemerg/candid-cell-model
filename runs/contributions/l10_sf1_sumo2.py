"""Sequential SUMO2 transfer competes with INHA capture of SF-1.

Compare first and second transfer extents at varying SUMO2 availability.
Include the singly tagged INHA site in the promoter and SF-1 balances.
Count one SUMO2 on free or bound intermediate and two on the final
form. Restrict the comparison to INHA before removal or redistribution
of the tagged cohort to other promoters.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l10_nr5a1 as sf, transcription as tx
from runs.contributions.l04_nr0b1 import sf1
from runs.contributions.l09_arf import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pias1 import pias1
from runs.contributions.l10_sumo2 import charged
from runs.nuclear_inventory import cell, nucleus


class Sf1SecondParalog(sf.Sf1Conjugation):
    source = (
        "Reactome R-HSA-4546385 assigns Lys194 and Lys119. Select PIAS1 "
        "and resolve one possible order, Lys194 before Lys119, with "
        "equal unit-input kinetics borrowed from l10_nr5a1. Two distinct "
        "acceptors, no SUMO chain. Allow transfer only to free receptor."
    )


class IntermediateBinding(sf.InhaBinding):
    source = (
        "PMID 18838537. Assume Lys194 alone preserves INHA binding while "
        "additional DBD modification excludes binding. Borrow unmodified "
        "rates. Site discrimination extrapolated to SUMO2."
    )


class IntermediateOutput(Component):
    source = (
        "PMC2630698 reports reduced CDK7-dependent phosphorylation with "
        "SF-1 SUMOylation. Assume half the unmodified per-site induction "
        "for the Lys194 state, with CDK7 implicit. No measured ratio."
    )
    output: Flow = reads_flow(U / T)
    site: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    relative = parameter(0.5, within=(0, 1))
    include = control(target=output, replace=output.baseline +
                      relative * ac.elongation.turnover * productive * site / (actb + aldh2 + 1 * U))


single = cell.stock(nucleus, "sumo2_nr5a1_k194", U)
double = cell.stock(nucleus, "sumo2_nr5a1_k194_k119", U)
bound = cell.stock(nucleus, "inha_sumo2_nr5a1_k194", U)
template = next(part for part in sf.parts if isinstance(part, sf.InhaOutput))
parts: tuple[Component, ...] = (
    Sf1SecondParalog(ligase=pias1, target=sf1, tagged=single, loaded=charged, spent=free).named("sf1_k194"),
    Sf1SecondParalog(ligase=pias1, target=single, tagged=double, loaded=charged, spent=free).named("sf1_k119"),
    Access(pool=single).named("sf1_k194_access"),
    Access(pool=sf.vacant).named("inha_vacant_access"),
    IntermediateBinding(free=single, vacant=sf.vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    IntermediateOutput(output=template.transcribe, site=bound, productive=ac.productive,
                       actb=tx.actb_available, aldh2=tx.aldh2_available),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (single, double, bound)}
