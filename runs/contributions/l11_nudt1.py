"""Two alternative cytosolic nucleotide pulses share active NUDT1.

Use separate oxidized substrates, never the intact GTP donor. The deoxy
route supplies pyrophosphate to the existing cyclase inhibition term.
The ribo route follows the literal GO:0008413 product assignment as a
conditional case only. Do not treat oxidized GDP as reusable normal GDP.
In each branch one base and three phosphate groups remain accounted for.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class OxidizedPurines(Component):
    source = (
        "R03 P36639 rows 252758-9 (IDA, GO:0008413), 252767 (EXP, "
        "GO:0035539), 252820 (IDA). PMID 11139615, human MTH1 kinetics "
        "support much lower efficiency for oxidized ribo-GTP than its "
        "deoxy counterpart. Do not infer the ribo cleavage bond from "
        "that ranking. GDP plus Pi follows RHEA:60032 as a hypothesis, "
        "distinct from monophosphate plus PPi for RHEA:31575. Assume "
        "one U substrate scales, 1/T deoxy turnover and an illustrative "
        "tenfold ribo penalty. Water, protons and Mg buffered."
    )
    enzyme: Stock = reads_amount(U)
    ribo: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    relative = parameter(0.1, nonnegative=True)
    _rate = turnover * enzyme / (ribo + deoxy + 1 * U)
    ribo_turnover = cycle(
        rate=relative * _rate * ribo,
        per_cycle=[spend(1, ribo), form(1, diphosphate), form(1, pi)],
        publish_extent=True,
    )
    deoxy_turnover = cycle(
        rate=_rate * deoxy,
        per_cycle=[spend(1, deoxy), form(1, monophosphate), form(1, ppi)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_nudt1", U)
ribo = cell.stock(cytosol, "oxo_gtp", U)
deoxy = cell.stock(cytosol, "oxo_dgtp", U)
diphosphate = cell.stock(cytosol, "oxo_gdp", U)
monophosphate = cell.stock(cytosol, "oxo_dgmp", U)
reaction = OxidizedPurines(
    enzyme=enzyme, ribo=ribo, deoxy=deoxy, diphosphate=diphosphate,
    monophosphate=monophosphate, pi=phosphate_c, ppi=ppi,
)
# Newly supplied NUDT1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_nudt1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as nudt1_location
from runs.nuclear_inventory import cell as nudt1_inventory
from runs.contributions.l09_turnover import Access as nudt1_access
nudt1_unloaded = nudt1_inventory.stock(nudt1_location, "nudt1_unloaded", U)
nudt1_retirement = 0.1 / T

supply = synthesis(nudt1_unloaded, 0.1 * U / T, source="Balanced enzyme supply at 1 U.")
loss = degradation(nudt1_unloaded, nudt1_retirement, source="Assumed lifetime ten deoxy turnover times.")
# The deoxy branch here and the misincorporation in l05b_oxo_dgtp_source
# both draw on 8-oxo-dGTP, so that pool needs one policy, kept with its
# declaration.
# The 8-oxo-GDP this ribo branch leaves is drawn on by both the NUDT18
# hydrolysis and the NDPK recharge in l05b_nudt18_oxo_gdp, so it needs
# one policy too.
parts: tuple[Component, ...] = (
    reaction, supply, loss, Access(pool=deoxy).named("oxo_dgtp_access"),
    Access(pool=diphosphate).named("oxo_gdp_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, ribo: 0 * U, deoxy: 0 * U, diphosphate: 0 * U, monophosphate: 0 * U,
}
start[nudt1_unloaded] = 0 * U
parts = (*parts,
    nudt1_access(pool=nudt1_unloaded).named("bl_nudt1_unloaded_access"),
    nudt1_access(pool=enzyme).named("bl_nudt1_competent_access"),
)
