"""Q14644 RASA3 (GAP1 IP4BP) holds Ins(1,3,4,5)P4 and resets Rap and Ras.

PMID 7637787 (Cullen 1995): the purified protein binds Ins(1,3,4,5)P4
with high affinity and isomer specificity. In vitro it is a GAP for
Rap and Ras. Only the Ras activity is inhibited by phospholipids
and specifically stimulated by Ins(1,3,4,5)P4. PMID 16431904 (Kupzig
2006): Km 213 and 42 micromolar and kcat 48 and 16 per s for Ras
and Rap. PMID 25705885 (mouse platelets): RASA3 restrains RAP1.

The recruited partner is IP4 from l12_itpkb. One IP4 sits on one
membrane RASA3. Held IP4 is withdrawn from ITPK1 and the other
IP4 users. In return the IP4-bound form resets HRAS-GTP at the
full measured ratio to Rap, while lipid-inhibited free RASA3 does
so weakly. Both forms reset RAP1B-GTP alike, lowering the supply
for talin docking. So an IP3 kinase pulse shifts RASA3 output
toward Ras without changing its Rap output.

The calcium channel annotation (PMID 10828023) rests on IP4-evoked
Ca flux in platelet plasma membranes that also contain GAP1 IP4BP.
The paper calls that role controversial and no channel partner is
identified, so no Ca flux is modeled. That is unknown, not zero.
PIP3 competition at the PH domain is also left out.

Niu et al. (PMID 35579278) estimate 1.79e4 RASA3 copies per primary
human hepatocyte. Keep its measured ratio to SH3BP5L (6.52e3) on the
scale assumed in l08_sh3bp5l, giving 0.3 U. Compartment and active
fraction are not resolved. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_rap1b import active as rap_on, idle as rap_off
from runs.contributions.l06_hras import off as ras_off, on as ras_on
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_itpkb import ip4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ip4Receptor(Component):
    source = (
        "PMID 7637787 and 16431904. Measured: the Ras to Rap ratio of "
        "kcat/Km, (48/213)/(16/42) = 0.59, with purified proteins. "
        "Borrowed: 1/(U T) Rap reset at unit GAP as for the other GAPs "
        "here. Assumed: dilute substrates, 1/(U T) IP4 capture with 10 T "
        "residence for a high-affinity site, and 10% residual Ras "
        "activity on lipid without IP4. Each GTPase keeps its GDP and "
        "one phosphate is released. Water buffered. The GAP is retained."
    )
    free: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    rap_gtp: Stock = reads_amount(U)
    rap_gdp: Stock = reads_amount(U)
    ras_gtp: Stock = reads_amount(U)
    ras_gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.1 / T, nonnegative=True)
    rap_activity = parameter(1 / (U * T), nonnegative=True)
    ras_activity = parameter(0.59 / (U * T), nonnegative=True)
    lipid_residual = parameter(0.1, within=(0, 1))
    bind = cycle(rate=capture * free * ligand,
                 per_cycle=[move(1, free, loaded), spend(1, ligand)], publish_extent=True)
    release = cycle(rate=escape * loaded,
                    per_cycle=[move(1, loaded, free), form(1, ligand)])
    reset_rap = cycle(rate=rap_activity * (free + loaded) * rap_gtp,
                      per_cycle=[move(1, rap_gtp, rap_gdp), form(1, pi)], publish_extent=True)
    reset_ras = cycle(rate=ras_activity * (lipid_residual * free + loaded) * ras_gtp,
                      per_cycle=[move(1, ras_gtp, ras_gdp), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "membrane_rasa3", U)
loaded = cell.stock(cytosol, "membrane_rasa3_ins1345p4", U)
receptor = Ip4Receptor(
    free=free, ligand=ip4, loaded=loaded, rap_gtp=rap_on, rap_gdp=rap_off,
    ras_gtp=ras_on, ras_gdp=ras_off, pi=phosphate_c,
).named("l08_rasa3_ip4_receptor")
# No RASA3 translation is modeled. The effective supply absorbs
# transcription, translation and membrane delivery.
supply = synthesis(free, 0.03 * U / T, source="Assumed supply balancing loss at 0.3 U free RASA3.")
loss = degradation(free, 0.1 / T, source="Assume 10 T free lifetime. IP4-bound RASA3 is protected.")
parts: tuple[Component, ...] = (
    receptor,
    Access(pool=free).named("l08_rasa3_access"),
    supply,
    loss,
)
start: dict[Stock, Quantity] = {free: 0.3 * U, loaded: 0 * U}
