"""Estimate the ATP-dependent subset of each recruited nuclear U2 cohort.

R03 CPX-2539 Description (ECO:0005547, inferred) links stable branch-site
engagement to ATP. Human 17S U2 reconstitution and structures in
https://pmc.ncbi.nlm.nih.gov/articles/PMC7614990/ Figs 2–3 distinguish
A-like, substrate-associated particles from ATP-remodelled particles
without substrate. Therefore require a recruited U2 signal as well as ATP.
Represent only the ATP-dependent route. Assign effective remodelling to
DDX46, an assumption given the evidence for Prp5 in yeast and displacement
of DDX46 from human particles. No specific stoichiometry follows from the
unresolved CPX-2539 roster.

Count a subset of each existing U2-U2AF commitment pool, with the same
release hazard. This mark records an A-like state, not additional particles,
RNA or completed splicing. DDX46 is reusable. Assume rapid nuclear exchange
with cytosolic adenine nucleotides and charge one ATP per transition,
omitting phosphate, water and failed attempts. Use a low-occupancy rate
chosen for competition with 1/T commitment release at unit pools. All
amounts and rates in U and T are illustrative.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, function, parameter,
    reads_amount, spend,
)
from runs.contributions import l04_u2af as af, l10_exchange as energy
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


@function(units_of="joint")
def waiting(joint: Quantity, marked: Quantity) -> Quantity:
    return joint - marked if joint.value > marked.value else 0 * U


ddx46 = cell.stock(nucleus, "active_ddx46", U)
actb_a = cell.stock(nucleus, "actb_u2_a_like", U)
aldh2_a = cell.stock(nucleus, "aldh2_u2_a_like", U)


def remodeling(name: str, recruitment: af.Recruitment, mark: Stock) -> Component:
    class Remodeling(Component):
        source = "CPX-2539 GO:1903241. Track stable engagement within recruited U2."
        joint: Stock = reads_amount(U)
        marked: Stock = reads_amount(U)
        enzyme: Stock = reads_amount(U)
        atp: Stock = reads_amount(U)
        adp: Stock = reads_amount(U)
        activity = parameter(1 / (U * U * T), nonnegative=True)
        engage = cycle(
            rate=activity * enzyme * atp * waiting.of(joint, marked),
            per_cycle=[spend(1, atp), form(1, adp), form(1, marked)],
            publish_extent=True,
        )
        clear = flow(
            source=marked, target=external("expired_u2_marks"),
            rate=recruitment.recycling * marked, publish_total=True,
        )

    return Remodeling(
        joint=recruitment.joint, marked=mark, enzyme=ddx46, atp=energy.atp_c, adp=energy.adp_c,
    ).named(name)


actb = remodeling("actb_u2_remodel", af.actb_loading, actb_a)
aldh2 = remodeling("aldh2_u2_remodel", af.aldh2_loading, aldh2_a)
# Assume slow turnover relative to 1/T commitment release and balance
# effective nuclear supply at the arbitrary initial active pool of 1 U.
# DDX46 (UniProt Q7L014, RHEA:13065) supplies the nucleus pool read by Remodeling.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_ddx46 = measured_lifetime("DDX46", ddx46)
expression_birth = expression_sources.supply(
    "DDX46", life_ddx46.arrival, life_ddx46.input(0.1 * U / T, 0.1 / T),
    source='Pool DDX46 synthesis, import and maturation.',
    route="nuclear", existing_message=True,
)
loss = life_ddx46.retire(0.1 / T, source="Illustrative first-order DDX46 retirement.")
parts: tuple[Component, ...] = (*expression_birth.parts, loss, actb, aldh2)
start: dict[Stock, Quantity] = {ddx46: 1 * U, actb_a: 0 * U, aldh2_a: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *life_ddx46.acquisition)
start.update(life_ddx46.start)
