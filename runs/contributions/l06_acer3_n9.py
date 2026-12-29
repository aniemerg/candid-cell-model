"""Human-GEM 2.2.0 MAR20077 (CC BY 4.0), RHEA:45357.
Compare sphingosine available to SPHK1 and C20 ester available
to elongation with varying ER ACER3. Acylation returns one CoA.
Hydrolysis recovers the C18 base and free 11Z C20, not the ester.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_acer3 as er
from runs.contributions.l01_naa80 import coa
from runs.contributions.l05_gondoate import product as donor
from runs.contributions.l05_nervonoyl import NervonoylTransfer
from runs.contributions.l09_sphingosine import lipid as sphingosine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class C20Transfer(NervonoylTransfer):
    source = (
        "J Lipid Res S0022-2275(20)40497-3 CERS4 C20 preference. "
        "Conditionally extrapolate from C20:0 to C20:1, using "
        "l05_nervonoyl dilute transfer 1/(U² T) on salvage bases."
    )


class GondoateRelease(er.UnsaturatedCeramidase):
    source = (
        "Q9NUN7 PMC2832947 C20:1 ceramide. Assume same unit-input "
        "1/T low-load coefficient as C20:4 dihydroceramide and "
        "rapid access to cytosol-facing kinase substrates."
    )


active = cell.stock(cytosol, "er_active_cers4", U)
ceramide = cell.stock(cytosol, "er_ceramide_c20_1", U)
acid = cell.stock(cytosol, "cis_11_eicosenoate", U)
parts: tuple[Component, ...] = (
    C20Transfer(synthase=active, acyl=donor, base=sphingosine, product=ceramide, coa=coa),
    GondoateRelease(enzyme=er.active, substrate=ceramide, sphingoid=sphingosine, acyl=acid),
    synthesis(active, 0.05 * U / T, source="Assume balance at unit active enzyme."),
    degradation(active, 0.05 / T, source="Borrow C16 synthase 20 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, ceramide: 0 * U, acid: 0 * U}
