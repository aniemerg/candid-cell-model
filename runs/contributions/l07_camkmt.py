"""Track a calmodulin Lys115 cohort into the existing matrix TMLHE reaction.

PMID 20975703 identifies the trimethylated product with recombinant human
CAMKMT. Follow an optional new cytosolic cohort, separate from the oxidized
repair pulse whose methyl state is unknown. Track one site per protein.
Three SAM become three SAH per completed site. After breakdown, count the
site as one free trimethyllysine (TML), then one matrix TML and finally
one hydroxylated precursor. Other fragments are outside the site balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_tmlhe import tml
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CamMethyl(Component):
    source = (
        "Q7Z624 isoform 1, RHEA:21556 repeated at one site. Assume equal "
        "step hazards of 1/T at unit enzyme and SAM as in l04_fbll1, fast "
        "nucleocytosolic donor exchange and buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=k * enzyme * before * donor,
                     per_cycle=[move(1, before, after), spend(1, donor), form(1, spent)],
                     publish_extent=True)


class TmlDelivery(Component):
    source = (
        "E9PJQ3, Mol Cell S1097276525007038, mitochondrial uptake of TML "
        "from methylated protein turnover. Assume complete hydrolysis of "
        "mature calmodulin with 20 T mean lifetime and negligible early "
        "loss. Assume inward transport at 1/T per unit carrier under matrix "
        "drawdown. Omit other cargos and collapse outer membrane passage."
    )
    mature: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    loss = parameter(0.05 / T, nonnegative=True)
    k = parameter(1 / (U * T), nonnegative=True)
    proteolysis = flow(source=mature, target=released, rate=loss * mature, publish_total=True)
    uptake = flow(source=released, target=imported, rate=k * carrier * released, publish_total=True)


enzyme = cell.stock(cytosol, "active_camkmt_iso1", U)
carrier = cell.stock(matrix, "inner_membrane_slc25a45", U)
released = cell.stock(cytosol, "trimethyllysine", U)
sites = tuple(cell.stock(cytosol, f"calmodulin_k115_me{i}", U) for i in range(4))
parts: tuple[Component, ...] = (
    *(CamMethyl(enzyme=enzyme, donor=sam, spent=sah, before=sites[i], after=sites[i+1])
      .named(f"camkmt_step_{i+1}") for i in range(3)),
    TmlDelivery(mature=sites[3], released=released, carrier=carrier, imported=tml),
    synthesis(enzyme, 0.05 * U / T, source="Assume 1 U reference CAMKMT."),
    degradation(enzyme, 0.05 / T, source="Borrow 20 T illustrative protein lifetime."),
    synthesis(carrier, 0.05 * U / T, source="Assume 1 U inserted transporter at balance."),
    degradation(carrier, 0.05 / T, source="Assume 20 T membrane lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, carrier: 1 * U, released: 0 * U,
                               **{site: 0 * U for site in sites}}
