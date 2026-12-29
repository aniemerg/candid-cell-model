"""O75879 RHEA:17521 PMID 19805282. Count competent mitochondrial
QRSL1:GATB:GATC units. GATB activates the tRNA-linked glutamate.
QRSL1 supplies amide nitrogen from free glutamine. The released
glutamate comes from the donor, not the tRNA. Use mature tRNA only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_ears2 as ears
from runs.contributions.l03_gls import glutamine
from runs.contributions.l03_mrps10 import small
from runs.contributions.l03_wars2 import product
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Transamidation(Component):
    source = (
        "Assume 1 T processing at unit substrate and enzyme amounts "
        "like EARS2. Pool activation and nitrogen transfer with no "
        "ammonium escape. Buffer water and protons."
    )
    enzyme: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    process = cycle(
        rate=activity * enzyme * intermediate * donor * atp,
        per_cycle=[move(1, intermediate, charged), move(1, donor, glutamate),
                   move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


class GlnExtension(ears.GluElongation):
    source = "Borrow WARS2 extension scale with implicit GTP for the next illustrative chain step."


active = cell.stock(matrix, "active_mito_gatcab", U)
charged = cell.stock(matrix, "gln_trna_gln", U)
extended = cell.stock(matrix, "gln_extended_peptide", U)
route = Transamidation(enzyme=active, intermediate=ears.intermediate, donor=glutamine,
                       glutamate=ears.glutamate, charged=charged, atp=atp_m, adp=adp_m, pi=phosphate)
elongate = GlnExtension(ribosomes=small, donor=charged, free=ears.gln, acceptor=product,
                        product=extended)
parts: tuple[Component, ...] = (
    route, elongate,
    synthesis(active, 0.05 * U / T, source="Assume unit assembled delivery."),
    degradation(active, 0.05 / T, source="Borrow EARS2 mean lifetime of 20 T."),
)
# At fixed WARS2 output vary GLS2 competition. The mature Gln tRNA
# count is free plus mischarged plus amidated before and after extension.
start: dict[Stock, Quantity] = {active: 1 * U, charged: 0 * U, extended: 0 * U}
