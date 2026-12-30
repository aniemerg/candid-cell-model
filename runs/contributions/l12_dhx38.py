"""Stage equivalents after the major spliceosome branching event.

R03 CPX-26467 Complex properties: DHX38 acts at C exit, before pre-C*-II.
PMID 35705093 resolves human pre-C*-I and II by cryo-EM (3.6 Å). Retain
these separate docked intermediates. Count one ligated junction opportunity
per completed progression, not another RNA or an extra EJC on ACTB/ALDH2.
The existing EJC readers model message demand independently. Availability
of a junction after ligation does not time the first recruitment of EJC.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter,
    reads_amount, spend,
)
from runs.contributions import l04_priming as prior, l10_exchange as energy
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class MajorSecondStep(Component):
    source = (
        "CPX-26467. Propagate the existing first-step flux, assuming its "
        "sole exit is branching. As for DHX16, debit one ATP per successful "
        "remodeling as an illustrative minimum and pool nuclear exchange "
        "with cytosol. Ignore phosphate. Assume sufficient step II factors "
        "and combine C* maturation and ligation. Match upstream per-stage "
        "times of 1 T at unit availability. Rates are assumed."
    )
    competent: Stock = reads_amount(U)
    branched: Stock = reads_amount(U)
    dhx38: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    ligated: Stock = reads_amount(U)
    remodeling = parameter(1 / (U * U * T), nonnegative=True)
    docking = parameter(1 / T, nonnegative=True)
    ligation = parameter(1 / T, nonnegative=True)
    enter = flow(source=external("first_step_events"), target=branched,
                 rate=prior.priming.branching * competent)
    rearrange = cycle(
        rate=remodeling * dhx38 * atp * branched,
        per_cycle=[spend(1, branched), spend(1, atp), form(1, adp), form(1, first)],
        publish_extent=True,
    )
    stabilize = flow(source=first, target=second, rate=docking * first)
    ligate = flow(source=second, target=ligated, rate=ligation * second, publish_total=True)


branched = cell.stock(nucleus, "major_c_stage", U)
first = cell.stock(nucleus, "major_pre_c_star_i", U)
second = cell.stock(nucleus, "major_pre_c_star_ii", U)
ligated = cell.stock(nucleus, "major_ligated_junction_opportunities", U)
dhx38 = cell.stock(nucleus, "active_dhx38", U)
processing = MajorSecondStep(
    competent=prior.competent, branched=branched, dhx38=dhx38, atp=energy.atp_c,
    adp=energy.adp_c, first=first, second=second, ligated=ligated,
)
# DHX38 (UniProt Q92620, RHEA:13065) supplies the nucleus pool read by MajorSecondStep.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "DHX38", dhx38, 0.1 * U / T,
    source='Borrow DHX16 supply scale including nuclear import.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    processing,
    *expression_birth.parts,
    degradation(dhx38, 0.1 / T, source="Balance synthesis at 1 U as for DHX16."),
)
start: dict[Stock, Quantity] = {
    dhx38: 1 * U, branched: 0 * U, first: 0 * U, second: 0 * U, ligated: 0 * U,
}
start.update(expression_birth.start)
