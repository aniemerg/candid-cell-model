"""Human-GEM 2.2.0 MAR08352 (CC BY 4.0), Q9Y2S2 RHEA:12892.
Restore the reduction omitted in l08_cryl1. Compare xylulose and CO2
arrival from C11orf54 across NADH inputs. Each reverse turnover
retains all six carbons and exchanges one NADH for one NAD+.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_cryl1 import dimer, gulonate, keto, nad, nadh, phosphate_c, route
from runs.contributions.l09_turnover import Access


class GulonateReduction(Component):
    source = (
        "Assume equal effective forward and reverse coefficients "
        "at buffered pH, carrying over the forward phosphate factor "
        "and pooled keto species. Unit apparent equilibrium ratio is "
        "illustrative. Hepatocyte totals (PMID 35579278) do not "
        "determine active cytosolic U. Share the existing enzyme."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    relative = parameter(1, nonnegative=True)
    reduce = cycle(rate=relative * route.oxidation * enzyme * substrate * donor
                   / (1 + route.inhibition * phosphate),
                   per_cycle=[move(1, substrate, product), move(1, donor, acceptor)],
                   publish_extent=True)


# The enzyme here follows the forward direction: when R-HSA-5661290 was wired,
# l08_cryl1 resolved the CRYL1 homodimer its own event names as the catalyst
# and moved the oxidation onto it, so the reduction reads the dimer too. One
# enzyme cannot be a monomer in one direction and a dimer in the other.
reverse = GulonateReduction(enzyme=dimer, substrate=keto, product=gulonate, donor=nadh,
                            acceptor=nad, phosphate=phosphate_c)
parts: tuple[Component, ...] = (reverse, Access(pool=keto).named("cytosolic_ketogulonate_access"))
start: dict[Stock, Quantity] = {}
