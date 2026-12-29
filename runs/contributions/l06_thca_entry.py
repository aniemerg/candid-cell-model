"""Human-GEM 2.2.0 MAR01624 (CC BY 4.0), RHEA:22977.
Compare BAAT and ACOT8 use of choloyl-CoA over ABCD3 inputs.
Follow one C27 chain and its CoA through activation, delivery,
epimerization and oxidation to the l05_thca 24E input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l05_thca import enoyl
from runs.contributions.l06_amacr import amacr, acox2, oxygen, peroxide, peroxisome
from runs.contributions.l06_baat import BileAcidLigase, ligase, free_coa, atp_c, amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolLigation(BileAcidLigase):
    source = (
        "Reactome R-HSA-192137. Use SLC27A5 on the cytosolic ER face "
        "for the 25R C27 acid. Assume dilute activation at the same "
        "1/(U³ T) scale as lithocholate. Mg and protons buffered."
    )


class EsterDelivery(Component):
    source = (
        "R-HSA-192325. Use net THCA-CoA delivery by an ABCD3 dimer. "
        "No assignment of microscopic hydrolysis or reactivation. "
        "Assume one effective ATP per delivered ester at 1/(U² T), "
        "not a measured coupling ratio. Water and protons buffered."
    )
    transporter: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transport = parameter(1 / (U * U * T), nonnegative=True)
    deliver = cycle(rate=transport * transporter * outer * donor,
                    per_cycle=[move(1, outer, inner), move(1, donor, spent), form(1, pi)],
                    publish_extent=True)


class SterolOxidation(Component):
    source = (
        "R-HSA-192335. Select 25S ester for ACOX2 after AMACR. "
        "Borrow symmetric 1/(U T) exchange and dilute 1/(U² T) "
        "oxidation from pristanoyl-CoA. FAD retained."
    )
    racemase: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    r: Stock = reads_amount(U)
    s: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    forward = flow(source=r, target=s, rate=exchange * racemase * r)
    back = flow(source=s, target=r, rate=exchange * racemase * s)
    convert = cycle(rate=oxidation * oxidase * s * gas,
                    per_cycle=[move(1, s, product), move(1, gas, oxidant)], publish_extent=True)


acid = cell.stock(cytosol, "thca_25r", U)
outer = cell.stock(cytosol, "thca_25r_coa", U)
abcd3 = cell.stock(peroxisome, "abcd3_dimer", U)
r = cell.stock(peroxisome, "thca_25r_coa", U)
s = cell.stock(peroxisome, "thca_25s_coa", U)
parts: tuple[Component, ...] = (
    SterolLigation(ligase=ligase, bile=acid, carrier=free_coa, ester=outer,
                    donor=atp_c, spent=amp, phosphate=ppi),
    EsterDelivery(transporter=abcd3, outer=outer, inner=r, donor=atp_c, spent=adp_c, pi=phosphate_c),
    SterolOxidation(racemase=amacr, oxidase=acox2, r=r, s=s, product=enoyl,
                    gas=oxygen, oxidant=peroxide).named("thca_entry_steroloxidation"),
    # The ligation here and the SLC27A2 activation in l05b_slc27a2_thca
    # both draw on the cytosolic acid, so it needs one policy. PMID
    # 11980911, cited by the borrowed ligase, assigns C27 activation to
    # SLC27A2 and C24 to SLC27A5: the catalyst used above is the C24
    # enzyme, which its owner may want to revisit.
    Access(pool=acid).named("thca_25r_acid_access"),
    Access(pool=s).named("thca_25s_access"),
    # PEX2 tagging in l09_pex2_pmp70 draws on the dimer beside the loss here.
    Access(pool=abcd3).named("abcd3_dimer_access"),
    synthesis(abcd3, 0.05 * U / T, source="Assume delivery balancing 1 U assembled dimers."),
    degradation(abcd3, 0.05 / T, source="Borrow illustrative ACOX2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {acid: 0 * U, outer: 0 * U, abcd3: 1 * U, r: 0 * U, s: 0 * U}
