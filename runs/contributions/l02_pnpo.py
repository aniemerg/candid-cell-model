"""An optional PMP pulse activates a finite cytosolic ALT1 cohort.

R03 Q9NVS9 row 716878 (IDA), GO:0010181, EC 1.4.3.5. Count FMN-loaded
PNPO. Oxygen and water buffered. One peroxide enters the existing cytosolic
pool per oxidation. PMID 32788630 supports PLP product inhibition in human
PNPO. Use a simple decreasing activity factor without fitting inhibition type.

R-HSA-70521 GPT dimer with pyridoxal phosphate on K314, cytosol.
Reactome curates a homodimer of P24298, citing PMID 1931970, the
human liver enzyme sequence. Both directions of transamination here,
in l03_gpt and in l10_gpt_c4 use PLP-loaded sites, and an
aminotransferase site needs both chains. The ALT1 sites were a
fixed cohort with no supply or loss. Now two new chains pair into
one dimer with two apo sites, and apo and loaded sites retire.
Chain supply then limits alanine and pyruvate exchange, and a
retired loaded site returns its PLP to the free pool, where it
inhibits PNPO or loads another site. Niu PMID 35579278 EV2 Tab3 row
3863: 3.23e5 GPT copies per hepatocyte, not mapped to U. No
half-life in the packet. Implemented, not executed.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l11_lat2 import alanine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class B6Salvage(Component):
    source = (
        "Q9NVS9. Assume product halves effective activity at 1 U and "
        "choose unit oxidation and loading hazards per T at unit reactants. "
        "ALT1 sites retain one cofactor per site. Their supply and "
        "loss are in SiteAssembly below."
    )
    enzyme: Stock = reads_amount(U)
    pmp: Stock = reads_amount(U)
    plp: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(
        rate=oxidation * enzyme * pmp / (1 + inhibition * plp),
        per_cycle=[spend(1, pmp), form(1, plp), form(1, peroxide), form(1, ammonium)],
        publish_extent=True,
    )
    load = cycle(
        rate=loading * apo * plp,
        per_cycle=[spend(1, apo), spend(1, plp), form(1, holo)],
    )


class Transamination(Component):
    source = (
        "NCBI Gene 2875, cytosolic GPT. Follow only forward turnover "
        "during an alanine challenge, assuming prompt product removal. "
        "Borrow the 1/T scale at unit inputs from B6Salvage. Share "
        "2-oxoglutarate with BBOX1 at up to two pools per T."
    )
    active: Stock = reads_amount(U)
    ala: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    pyr: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * active * ala * acceptor,
        per_cycle=[spend(1, ala), spend(1, acceptor), form(1, pyr), form(1, glu)],
        publish_extent=True,
    )


class SiteAssembly(Component):
    source = (
        "Assumed. Two chains pair at 1/(U T) into a stable dimer with "
        "two apo sites. Chains pair before PLP binds. Loaded sites "
        "retire singly with an assumed 20 T mean life and release "
        "PLP intact. The protein part leaves the tracked cell. No "
        "measured association rate or ALT1 lifetime."
    )
    chain: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    plp: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    retirement = parameter(0.05 / T, nonnegative=True)
    pair = cycle(rate=joining * chain * chain,
                 per_cycle=[spend(2, chain), form(2, apo)], publish_extent=True)
    retire = cycle(rate=retirement * holo,
                   per_cycle=[spend(1, holo), form(1, plp)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_pnpo", U)
pmp = cell.stock(cytosol, "pyridoxamine_phosphate", U)
plp = cell.stock(cytosol, "pyridoxal_phosphate", U)
ammonium = cell.stock(cytosol, "pnpo_ammonium", U)
apo = cell.stock(cytosol, "apo_alt1_sites", U)
holo = cell.stock(cytosol, "plp_alt1_sites", U)
# Rest point, arithmetic in U and T. Site loss 0.05/T at 1 U of
# sites needs 0.025 U/T of dimers, so free chain rests at its square
# root, 0.158114 U. Supply is two per dimer plus the free loss:
# 0.05 + 0.0079057 = 0.0579057 U/T. Apo plus loaded sites stay at
# 1 U whatever the loading. The supply absorbs translation and
# folding. No Translation makes GPT.
chain = cell.stock(cytosol, "free_alt1_chain", U)
salvage = B6Salvage(enzyme=enzyme, pmp=pmp, plp=plp, peroxide=cytosolic,
                     ammonium=ammonium, apo=apo, holo=holo)
alt = Transamination(active=holo, ala=alanine, acceptor=keto, pyr=pyruvate, glu=glutamate)
parts: tuple[Component, ...] = (
    salvage, alt,
    SiteAssembly(chain=chain, apo=apo, holo=holo, plp=plp).named("l03b_alt1_dimer_assembly"),
    Access(pool=chain).named("l03b_free_alt1_chain_access"),
    Access(pool=apo).named("l03b_apo_alt1_site_access"),
    synthesis(chain, 0.0579057 * U / T, source="Balance 1 U of ALT1 sites and free chain loss."),
    degradation(chain, 0.05 / T, source="Assumed 20 T mean life of an unpaired chain."),
    degradation(apo, 0.05 / T, source="Assumed 20 T mean life, as for loaded sites."),
    synthesis(enzyme, 0.1 * U / T, source="Effective flavin-loaded arrival balancing idle loss."),
    degradation(enzyme, 0.1 / T, source="Assumed 10 T lifetime spanning the pulse."),
)
# Compare alanine use after a 1 U PMP pulse with oxidation disabled or active.
# PMP + free PLP + holo is fixed. No added vitamin cohort by default.
start: dict[Stock, Quantity] = {
    chain: 0.158114 * U,
    enzyme: 1 * U, pmp: 0 * U, plp: 0 * U, ammonium: 0 * U, apo: 1 * U, holo: 0 * U,
}
