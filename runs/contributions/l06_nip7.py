"""Q9Y221. Human NIP7 processing phenotype (PMID 20798176)
implicates ITS1 processing. Resolve the site 2 contribution of
NIP7 after early 5-prime processing, without equating human
intermediates to yeast 27S. Assume RNase MRP as the nuclease
(PMID 40413743), no requirement for direct NIP7-MRP contact.
Compare RPS19 demand and subsequent 18S-E at equal post-A1 input.
Each assisted exit releases one processing set and one of each
coding region. Leave direct MRP and RRP1 exits intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_rpp40 import mrp, processing
from runs.contributions.l05_processome import post, available, remainder
from runs.contributions.l05_rrp1 import waiting
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Nip7Assistance(Component):
    source = (
        "Assume rapid NIP7 binding to pre-rRNA facilitates presentation. "
        "Model the extra flux with the MRP unit rate and half-maximal "
        "assistance at the RRP1 0.25 U scale. Follow this increment "
        "through RPS19 only. No inference of absolute 21S abundance."
    )
    regulator: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    midpoint = parameter(0.25 * U, within=(0.001, 1000))
    separate = cycle(
        rate=processing.activity * nuclease * particle * regulator / (midpoint + regulator),
        per_cycle=[spend(1, particle), form(1, recovered), form(1, small), form(1, large)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "nucleolar_nip7", U)
parts: tuple[Component, ...] = (
    Nip7Assistance(regulator=active, nuclease=mrp, particle=post, recovered=available,
                   small=waiting, large=remainder),
    synthesis(active, 0 * U / T, source="Optional competent NIP7 input."),
    degradation(active, 0.1 / T, source="Borrow 10 T RRP1 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


# NIP7 (UniProt Q9Y221, GO:0005730) supplies the nucleus pool read by Nip7Assistance.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_nip7 = measured_lifetime("NIP7", active)
parts = life_nip7.renew(parts)
start.update(life_nip7.start)
expression_birth = expression_sources.replace_supply(
    parts, "NIP7", life_nip7.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
