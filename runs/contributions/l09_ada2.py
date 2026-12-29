"""Q9NZK5, RHEA:24408. Secreted active dimer sites consume extracellular
adenosine. PMID 15926889 apparent Km 2.25 mM. Assume an effective
1 mM/U in this bath and permissive acidity. The available proton pool
counts equivalents and does not set pH. One water buffered per turnover.

Follow released inosine through ENT1 and PNP, using the erythrocyte
connection in doi:10.1038/s41421-026-00877-6 as a branch hypothesis.
Each net phosphorolysis supplies one R1P to PGM2. Adenosine transport
and competing ENT1 substrates are omitted from this conditional pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l01_pnp as pnp
from runs.contributions.l06_loxl2 import ammonium
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mct1 import h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InosineSupply(Component):
    source = (
        "Assume maximal 1/T turnover at unit accessible protons, and "
        "symmetric low-load transport in equal effective volumes with "
        "one-T transit at unit carrier. Track external stocks as MCT1 does."
    )
    enzyme: Stock = reads_amount(U)
    adenosine: Stock = reads_amount(U)
    proton: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    half = parameter(2.25 * U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    deaminate = cycle(
        rate=turnover * enzyme * proton * adenosine / (half + adenosine),
        per_cycle=[move(1, adenosine, outside), spend(1, proton), form(1, nitrogen)],
        publish_extent=True,
    )
    enter = flow(source=outside, target=inside, rate=exchange * carrier * outside)
    exit_cell = flow(source=inside, target=outside, rate=exchange * carrier * inside)


class InosineExchange(pnp.GuanosineExchange):
    source = "Human P00491 inosine phosphorolysis. Borrow guanosine rates and reverse bias."


active = cell.stock(cytosol, "secreted_ada2_sites", U)
carrier = cell.stock(cytosol, "surface_ent1", U)
adenosine = cell.stock(cytosol, "adenosine_outside", U)
outside = cell.stock(cytosol, "inosine_outside", U)
inside = cell.stock(cytosol, "inosine", U)
base = cell.stock(cytosol, "hypoxanthine", U)
route = InosineSupply(enzyme=active, adenosine=adenosine, proton=h_out,
                      nitrogen=ammonium, outside=outside, inside=inside, carrier=carrier)
salvage = InosineExchange(enzyme=pnp.active, nucleoside=inside, pi=pnp.phosphate_c,
                          base=base, ribose=pnp.ribose)
parts: tuple[Component, ...] = (
    route, salvage, Access(pool=inside).named("inosine_access"),
    *(rule for protein in (active, carrier) for rule in (
        synthesis(protein, 0.05 * U / T, source="Assume unit steady exterior supply."),
        degradation(protein, 0.05 / T, source="Borrow PNP 20 T lifetime."),
    )),
)
# Sum adenosine, both inosines and hypoxanthine to track purine rings.
start: dict[Stock, Quantity] = {
    active: 1 * U, carrier: 1 * U, adenosine: 0 * U, outside: 0 * U, inside: 0 * U, base: 0 * U,
}
