"""A translated RhoA cohort shares ribosomes and the cytosolic PPi pool.

CPX-2157 Description (ECO:0000353) gives one lipid transfer per substrate.
RhoA prenylation and RhoGDI binding in vitro (PMID 25223799) motivate a
soluble prenylated intermediate before membrane association. Fold buffered
GDI availability, release and further processing into effective rates.
Membrane association alone does not imply GTP loading. Closed client
cohort over the short pulse, with no proteolysis or membrane specificity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow
from runs.contributions import translation as tr
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l09_turnover import Access


class Geranylgeranylation(Component):
    source = (
        "CPX-2157. Assume Zn-loaded enzyme and low substrate occupancy. "
        "At 1 U enzyme and GGPP use a 1 T transfer time, comparable to "
        "translation. Assume twice as rapid attachment as extraction."
    )
    active: Stock = reads_amount(U)
    ggpp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    docking = parameter(1 / T, nonnegative=True)
    extraction = parameter(0.5 / T, nonnegative=True)
    prenylate = cycle(
        rate=transfer * active * ggpp * client,
        per_cycle=[spend(1, ggpp), spend(1, client), form(1, soluble), form(1, ppi)],
        publish_extent=True,
    )
    associate = flow(source=soluble, target=membrane, rate=docking * soluble)
    extract = flow(source=membrane, target=soluble, rate=extraction * membrane)


message = cell.stock(cytosol, "rhoa_mrna", U)
engaged = cell.stock(cytosol, "rhoa_ribosomes", U)
client = cell.stock(cytosol, "unprenylated_rhoa", U)
soluble = cell.stock(cytosol, "soluble_prenylated_rhoa", U)
membrane = cell.stock(cytosol, "membrane_rhoa", U)
ggpp = cell.stock(cytosol, "ggpp", U)
active = cell.stock(cytosol, "active_ggtase_i", U)
translate = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=client,
).named("translate_rhoa")
processing = Geranylgeranylation(
    active=active, ggpp=ggpp, ppi=ppi, client=client, soluble=soluble, membrane=membrane,
)
supply = synthesis(active, 0.1 * U / T, source="Assume steady assembly at 1 U active enzyme.")
loss = degradation(active, 0.1 / T, source="Assume 10 T active lifetime.")
parts: tuple[Component, ...] = (
    translate, processing, supply, loss,
    # GGPP is spent by RhoA prenylation here, by the GGTase-III route of
    # l11_ykt6, by l03_nudt18 and by the MRAS chain of
    # l12_mras_prenylation. It had no allocation policy; its owner
    # carries the one policy for it.
    Access(pool=ggpp).named("ggpp_donor_access"),
    # The soluble prenylated RhoA pool is spent by membrane association
    # here and by the RhoGDI-alpha capture of l12_arhgdia (PMID 8262133),
    # which makes the GDI availability this file folded into its effective
    # rates into a finite stock. Its owner carries the one policy for it.
    Access(pool=soluble).named("soluble_prenyl_rhoa_access"),
)
# Supply stable RhoA templates explicitly. Count transferred lipid in both product states.
start: dict[Stock, Quantity] = {
    message: 0 * U, engaged: 0 * U, client: 0 * U, soluble: 0 * U, membrane: 0 * U,
    ggpp: 1 * U, active: 1 * U,
}
