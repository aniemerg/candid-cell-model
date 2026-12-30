"""Acidic lysosomal NAAA pulse, followed by conditional lipid release.

Q02083, RHEA:17505, and RHEA:20856 in l09_naaa_ceramide, which adds the
very low ceramide activity the same study reports and which competes for
this site, so the denominator here carries lysosomal ceramide too.
Use mature cleaved human NAAA and apparent Km
21 µM for palmitoylethanolamine in the human enzyme study (PMID
22040171). Keep the 97 µM estimate (PMID 15655246) separate. Assume
84 µM/U accessible lipid for this assay-inspired saturation only.
Each cleavage adds one palmitate to the same lumenal pool as PPT1
and CLN5. Follow the other product in the lysosome until export is
resolved. Buffer water and hold the compartment acidic.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l08_fabp1 import bath
from runs.contributions.l09_galc import lipid as ceramide
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ppt1 import lipid
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcidAmidase(Component):
    source = (
        "At Km assume 1/T depletion with unit mature enzyme as for "
        "PPT1. PMID 32070194 reports lysosomal exocytosis of fatty "
        "acids in hepatocyte models. Borrow this route for a mixed "
        "palmitate cohort only when supplied with exocytic capacity. "
        "Pool vesicle traffic in a one-T release at unit capacity."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    # Lysosomal ceramide occupies the same site (PMID 15655246); see
    # l09_naaa_ceramide for the branch that turns it over.
    rival: Stock = reads_amount(U)
    ethanolamine: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    half = parameter(0.25 * U)
    turnover = parameter(0.5 / T, nonnegative=True)
    traffic = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=turnover * enzyme * substrate / (half + substrate + rival),
                      per_cycle=[move(1, substrate, product), form(1, ethanolamine)],
                      publish_extent=True)
    export = flow(source=product, target=outside, rate=traffic * capacity * product, publish_total=True)


active = cell.stock(lysosome, "mature_naaa", U)
substrate = cell.stock(lysosome, "palmitoylethanolamine", U)
head = cell.stock(lysosome, "ethanolamine", U)
capacity = cell.stock(lysosome, "fatty_acid_exocytosis_capacity", U)
route = AcidAmidase(enzyme=active, substrate=substrate, ethanolamine=head,
                    product=lipid, capacity=capacity, outside=bath, rival=ceramide)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume steady lysosomal maturation at 1 U."),
    degradation(active, 0.1 / T, source="Borrow PPT1 illustrative lifetime."),
)
# Vary substrate with a fixed positive short-pulse exocytosis capacity
# to compare FATP1 capture. No exocytic release in the reference case.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, head: 0 * U, capacity: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_naaa = measured_lifetime("NAAA", active)
parts = life_naaa.renew(parts)
start.update(life_naaa.start)
