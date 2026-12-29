"""Human-GEM MAR09944. Track 11Z C18:1 separately from 9Z oleate.
Use l06_vaccenate supply and a droplet-bound fraction of the ER
sterol pool. PMID 21641547 supports macrophage autophagic delivery
of cholesteryl esters to LIPA. Route one ester per LC3-PE patch
as in l06_lipa_lin. No inference of isomer selectivity.

Vary LC3 charging during a cis-vaccenoyl pulse. Compare C20 n7
elongation and free sterol delivery by NPC. One CoA is released
at storage. One sterol traverses patch, carrier and lumen, with
one cis-vaccenate left in lysosomes after release. Acid export
unresolved. Exclude direct hydrolysis of this committed cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_lipa_lin as lin
from runs.contributions.l01_soat1 import SterolStorage, active, cholesterol, coa
from runs.contributions.l06_vaccenate import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VaccenateStorage(SterolStorage):
    source = (
        "Assume SOAT1 accepts this C18:1 isomer at half the oleate "
        "coefficient under dilute acyl loading as for C16:1 in "
        "l06_soat1_palmn. Immediate droplet partition. Optional "
        "activity, suggest 1/(U T) in the macrophage comparison."
    )


class VaccenateSalvage(lin.PalmitateSalvage):
    source = (
        "P38571 MAR09944. Assume acidic LIPA activity 0.5/(U T) "
        "as for oleate with buffered water and proton."
    )


ph = lin.ph
ldl = lin.ldl
patch = cell.stock(cytosol, "droplet_cholesteryl_cis_vaccenate", U)
carrier = cell.stock(cytosol, "lc3_pe_cholesteryl_cis_vaccenate", U)
ester = cell.stock(ldl.lysosome, "cholesteryl_cis_vaccenate", U)
acid = cell.stock(ldl.lysosome, "cis_vaccenate", U)
store = VaccenateStorage(enzyme=active, sterol=cholesterol, donor=product, ester=patch,
                         coa=coa, activity=0 / (U * T))
parts: tuple[Component, ...] = (
    store,
    ph.Expansion(catalyst=ph.active, cargo=patch, charged=ph.charged, lipid=ph.lipid,
                 closed=carrier).named("vaccenate_lipophagy"),
    ph.AutophagicDelivery(closed=carrier, ready=ph.ready, cis=ph.cis, delivered=ester,
                          outer=ph.outer, available=ph.lys.ready,
                          spent=ph.lys.spent).named("vaccenate_lysosomal_delivery"),
    VaccenateSalvage(enzyme=ldl.lipa, substrate=ester, sterol=ldl.sterol, acid=acid),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (patch, carrier, ester, acid)}
