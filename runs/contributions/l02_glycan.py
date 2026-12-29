"""Short pulse at the cytosolic face of the ER, represented in cytosol.

R03 CPX-26757 Description and RHEA:23380 specify the second transfer.
The (0) entries do not resolve stoichiometry. Purified human enzyme with
synthetic GlcNAc-PP-dolichol in the LC/MS assay (PMID 36200043,
https://pubmed.ncbi.nlm.nih.gov/36200043/) supports active ALG13 isoform
2 with ALG14. Count preassembled active dimers, not total ALG13.

Q9NP73, PMID 36200043. Apparent acceptor Km 94.1 µM at pH 7.5
and 37 °C for GlcNAc-PP-dolichol. Membrane accessibility and amount
conversion unresolved. Use 1 U as the illustrative half scale and
keep UDP-GlcNAc dilute. Match the earlier 1 U/T rate at unit inputs.
Product feeds l11_alg1. NDPK turnover remains in l12_nme1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecondTransfer(Component):
    source = (
        "CPX-26757, GO:0004577 and PMID 36200043. Count lipid ready for "
        "the next step, without assuming that further mannose transfer occurs."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(2 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * donor * acceptor / (half + acceptor),
        per_cycle=[spend(1, donor), spend(1, acceptor), form(1, product), form(1, udp)],
        publish_extent=True,
    )


class UridineRecharge(Component):
    source = (
        "Human nucleoside diphosphate kinase EC 2.7.4.6, UniProt A0ACI8SJT9 "
        "UDP + ATP reaction (automatic annotation). Pool active cytosolic "
        "kinases without assigning isoform specificity. Assume net forward "
        "flux into a sequestered UTP cohort. Reversal and other donors omitted."
    )
    enzyme: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recharge = cycle(
        rate=activity * enzyme * udp * atp,
        per_cycle=[spend(1, udp), spend(1, atp), form(1, utp), form(1, adp)],
        publish_extent=True,
    )


dimer = cell.stock(cytosol, "er_alg13_2_alg14", U)
donor = cell.stock(cytosol, "udp_glcnac", U)
lipid = cell.stock(cytosol, "er_glcnac_pp_dol", U)
ready = cell.stock(cytosol, "er_glcnac2_pp_dol", U)
udp = cell.stock(cytosol, "udp", U)
utp = cell.stock(cytosol, "utp_reserved", U)
kinase = cell.stock(cytosol, "active_ndpk", U)

transfer = SecondTransfer(enzyme=dimer, donor=donor, acceptor=lipid, product=ready, udp=udp)
reuse = UridineRecharge(enzyme=kinase, udp=udp, utp=utp, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    transfer, reuse,
    synthesis(dimer, 0.05 * U / T, source="Assume assembly balancing 1 U dimer."),
    degradation(dimer, 0.05 / T, source="Borrow ALG1 effective 20 T lifetime."),
)
start: dict[Stock, Quantity] = {
    dimer: 1 * U, donor: 1 * U, lipid: 0 * U, ready: 0 * U,
    udp: 0 * U, utp: 0 * U, kinase: 1 * U,
}
