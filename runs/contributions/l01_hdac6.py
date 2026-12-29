"""Reactome R-HSA-5618331. Follow a supplied KRIT1-site cohort, here
one mature alpha-GTP beta-GDP lattice dimer per site. No new polymer seed.
Compare acetate and IFT74 delivery with and without mobile HDAC6 after
compression. Include returned dimers and their downstream uses in the site
balance. Unrelated aggregate-bound HDAC6 remains on its cargo.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_atat1 import marked, broken, broken_ac
from runs.contributions.l01_tbcd import resting
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l12_krit_tracks import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TubulinDeacetylation(Component):
    source = (
        "PMID 28912522, purified human HDAC6, >1500-fold faster on free "
        "dimers than polymer. Use 1500 as a provisional rate ratio in "
        "the dilute regime. Assume unit free-dimer hazard at 1 U enzyme "
        "and 1 T disassembly after damage. Buffer water. Limit recycling "
        "to deacetylated dimers during this pulse, leaving unprocessed "
        "K40ac dimers explicit. Use existing TBCD exchange after release."
    )
    enzyme: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    broken: Stock = reads_amount(U)
    damaged_ac: Stock = reads_amount(U)
    soluble_ac: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    disassembly = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    lattice_activity = parameter((1 / 1500) / (U * T), nonnegative=True)
    erase = cycle(rate=lattice_activity * enzyme * lattice,
                  per_cycle=[move(1, lattice, bare), form(1, product)], publish_extent=True)
    release = flow(source=broken, target=recovered, rate=disassembly * broken)
    release_ac = flow(source=damaged_ac, target=soluble_ac, rate=disassembly * damaged_ac)
    recover = cycle(rate=activity * enzyme * soluble_ac,
                    per_cycle=[move(1, soluble_ac, recovered), form(1, product)], publish_extent=True)


mobile = cell.stock(cytosol, "active_mobile_hdac6", U)
dimer = cell.stock(cytosol, "alpha_k40ac_gtp_beta_gdp", U)
parts: tuple[Component, ...] = (
    TubulinDeacetylation(enzyme=mobile, lattice=marked, bare=sites, broken=broken,
                         damaged_ac=broken_ac, soluble_ac=dimer, recovered=resting, product=acetate),
    synthesis(mobile, 0.05 * U / T, source="Match ATAT1 reference supply at 1 U."),
    degradation(mobile, 0.05 / T, source="Borrow ATAT1 20 T active lifetime."),
)
start: dict[Stock, Quantity] = {mobile: 1 * U, dimer: 0 * U}
