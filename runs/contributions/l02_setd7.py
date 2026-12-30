"""Conditional TAF10 recruitment before promoter selection.

Q8WTS6, PMID 16415881. Use the TAF10 peptide apparent Km (12 µM)
as motivation for saturation. The 29 µM H3 value is a different
substrate and nucleosomes are poor substrates. PMID 15099517 reports
stronger Pol II interaction after TAF10 monomethylation and gene-specific
transcriptional effects. Resolve binding only. Do not assign a global
change to initiation. Include both complexes in the Pol II inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.accessibility import free
from runs.contributions.l07_kmt2a import sam, sah
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Taf10Recruitment(Component):
    source = (
        "Assume 1 U half scale for accessible TAF10, no concentration "
        "conversion. Match KMT2A 0.3/T at unit inputs. Model enhanced "
        "affinity by doubling Pol II residence from 1 to 2 T. No "
        "change to association assumed. Only free TAF10 is modified."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    enriched: Stock = reads_amount(U)
    activity = parameter(0.6 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    slow = parameter(0.5 / T, nonnegative=True)
    modify = cycle(rate=activity * enzyme * donor * substrate / (half + substrate),
                   per_cycle=[move(1, donor, spent), move(1, substrate, methyl)],
                   publish_extent=True)
    dock = cycle(rate=bind * substrate * pol,
                 per_cycle=[move(1, substrate, basal), spend(1, pol)])
    leave = cycle(rate=release * basal,
                  per_cycle=[move(1, basal, substrate), form(1, pol)])
    recruit = cycle(rate=bind * methyl * pol,
                    per_cycle=[move(1, methyl, enriched), spend(1, pol)])
    detach = cycle(rate=slow * enriched,
                   per_cycle=[move(1, enriched, methyl), form(1, pol)])


active = cell.stock(nucleus, "active_setd7", U)
taf, me1, basal, enriched = (
    cell.stock(nucleus, "taf10_" + state, U)
    for state in ("accessible", "me1", "pol_ii", "me1_pol_ii")
)
parts: tuple[Component, ...] = (
    Taf10Recruitment(enzyme=active, substrate=taf, methyl=me1, donor=sam,
                     spent=sah, pol=free, basal=basal, enriched=enriched),
    synthesis(active, 0.05 * U / T, source="Assume 1 U balanced nuclear supply."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime beyond recruitment pulse."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, taf: 0 * U, me1: 0 * U, basal: 0 * U, enriched: 0 * U,
}


# SETD7 (UniProt Q8WTS6, RHEA:60264) supplies the nucleus pool read by Taf10Recruitment.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_setd7 = measured_lifetime("SETD7", active)
parts = life_setd7.renew(parts)
start.update(life_setd7.start)
expression_birth = expression_sources.replace_supply(
    parts, "SETD7", life_setd7.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
