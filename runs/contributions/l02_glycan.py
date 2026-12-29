"""Short pulse at the cytosolic face of the ER, represented in cytosol.

R03 CPX-26757 Description and RHEA:23380 specify the second transfer.
The (0) entries do not resolve stoichiometry. Purified human enzyme with
synthetic GlcNAc-PP-dolichol in the LC/MS assay (PMID 36200043,
https://pubmed.ncbi.nlm.nih.gov/36200043/) supports active ALG13 isoform
2 with ALG14. Count active dimers assembled from the short isoform.

Q9NP73, PMID 36200043. Apparent acceptor Km 94.1 µM at pH 7.5
and 37 °C for GlcNAc-PP-dolichol. Membrane accessibility and amount
conversion unresolved. Use 1 U as the illustrative half scale and
keep UDP-GlcNAc dilute. Match the earlier 1 U/T rate at unit inputs.
Product feeds l11_alg1. NDPK turnover remains in l12_nme1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlgMembraneAssembly(Component):
    source = (
        "Q96F25 PMID 36200043. Model productive coassembly during delivery "
        "on the cytosolic ER face. Assume stable 1:1 pairing and 0.2/(U T) "
        "to recover 0.05 U/T assembly at 0.5 U each. Hepatocyte total "
        "32500 ALG14 copies (PMID 35579278 EV2 row 8094) leaves free "
        "fraction and conversion to U unresolved."
    )
    adapter: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    encounter = parameter(0.2 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    adapter_access = share(adapter, capacity=limit * adapter, grant=proportional)
    catalytic_access = share(catalytic, capacity=limit * catalytic, grant=proportional)
    recruit = cycle(rate=encounter * adapter * catalytic,
                    per_cycle=[spend(1, adapter), spend(1, catalytic), form(1, assembled)],
                    publish_extent=True)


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


alg13 = cell.stock(cytosol, "er_nascent_alg13_isoform2", U)
alg14 = cell.stock(cytosol, "er_free_alg14", U)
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
    AlgMembraneAssembly(adapter=alg14, catalytic=alg13, assembled=dimer),
    *(rule for partner in (alg13, alg14) for rule in (
        synthesis(partner, 0.1 * U / T, source="Balance pairing and free turnover equally."),
        degradation(partner, 0.1 / T, source="Assume half the assembled lifetime."),
    )),
    degradation(dimer, 0.05 / T, source="Borrow ALG1 effective 20 T lifetime."),
    # One policy for the shared UDP-GlcNAc donor, declared with the stock in
    # its owner's file. The ALG13:ALG14 transfer above, l02_oga's O-GlcNAc
    # writer and l11b_prkag1_oglcnac all spend this pool.
    Access(pool=donor).named("udp_glcnac_access"),
)
start: dict[Stock, Quantity] = {
    alg13: 0.5 * U, alg14: 0.5 * U, dimer: 1 * U, donor: 1 * U, lipid: 0 * U, ready: 0 * U,
    udp: 0 * U, utp: 0 * U, kinase: 1 * U,
}
