"""P04181 RHEA:25160. The PLP-loaded matrix enzyme transfers the
terminal amino group of ornithine to 2-oxoglutarate. In a common
matrix volume the two-by-two concentration ratio equals the amount
ratio. PMC5372011 reports apparent K of 50–70 at 25 C and pH 7.1.
Borrow 60 assuming total rapidly equilibrating P5C/GSA approximates
the assay product. Matrix pH, temperature and cyclization can shift it.

R-HSA-70639 OAT hexamer. The human crystal structure is a hexamer of
three dimers, and each PLP site is built from both chains of a dimer
(PMID 9514741). A lone chain is therefore inactive. Count one U of
plp_loaded_oat as assembled hexamers made from six chains of one
free matrix pool. Dimers on the way to the hexamer are not resolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_cps1 import ornithine
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l05_aldh4a1 import p5c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OrnithineTransfer(Component):
    source = (
        "P04181. Dilute reversible approximation. Assume 0.5/T forward "
        "at unit OAT and ketoacid to match ALDH4A1 use. Cap combined "
        "ornithine withdrawal by OTC and OAT at 3/T."
    )
    enzyme: Stock = reads_amount(U)
    orn: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    rate_constant = parameter(0.5 / (U * U * T), nonnegative=True)
    access = share(orn, capacity=limit * orn, grant=proportional)
    forward = cycle(
        rate=rate_constant * enzyme * orn * keto,
        per_cycle=[spend(1, orn), spend(1, keto), form(1, aldehyde), form(1, glu)],
        publish_extent=True,
    )
    reverse = cycle(
        rate=rate_constant * enzyme * aldehyde * glu / 60,
        per_cycle=[spend(1, aldehyde), spend(1, glu), form(1, orn), form(1, keto)],
        publish_extent=True,
    )


class HexamerAssembly(Component):
    source = (
        "PMID 9514741 hexamer with shared dimer active sites. Collapse "
        "pairing and trimerization of dimers into one step second order "
        "in free chains. Assume 1/(U T) joining, PLP bound on import "
        "and no dissociation; none of these is measured. Each assembled "
        "unit keeps the rate earlier assigned to one U of holoenzyme."
    )
    chain: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    join = cycle(
        rate=joining * chain * chain,
        per_cycle=[spend(6, chain), form(1, assembled)], publish_extent=True,
    )


active = cell.stock(matrix, "plp_loaded_oat", U)
chain = cell.stock(matrix, "free_oat_chain", U)
reaction = OrnithineTransfer(enzyme=active, orn=ornithine, keto=alpha_ketoglutarate,
                             aldehyde=p5c, glu=glutamate)
parts: tuple[Component, ...] = (
    reaction,
    HexamerAssembly(chain=chain, assembled=active).named("l03_oat_hexamer_assembly"),
    Access(pool=chain).named("free_oat_chain_access"),
    synthesis(
        chain, 0.6316 * U / T,
        source=(
            "Effective matrix import of PLP-bound chains. Balances 1 U of "
            "hexamer, six chains per unit at 0.1/T, plus 0.1/T loss of "
            "the 0.3162 U free pool. Measured hepatocyte OAT is 1.33e5 "
            "copies per cell (Niu et al., PMID 35579278, row 3102); the "
            "U scale here is not yet mapped to copies."
        ),
    ),
    degradation(chain, 0.1 / T, source="Assume free chains share the assembled lifetime."),
    degradation(
        active, 0.1 / T,
        source="Borrow ALDH4A1 mean lifetime of 10 T. No OAT row in the hepatocyte half-life table.",
    ),
)
# At fixed ORC input and carbamoyl phosphate, compare OTC output.
# Net forward extent removes one ornithine and delivers one P5C/GSA.
# Free chains rest where joining 0.3162**2 equals hexamer loss 0.1 U/T.
start: dict[Stock, Quantity] = {active: 1 * U, chain: 0.3162 * U}
