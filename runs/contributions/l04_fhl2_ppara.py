"""Let PPARA-induced FHL2 hold ligand-bound androgen receptor.

R-HSA-1989747. Reactome lists positive regulation by the PPARA:RXRA
coactivator complex, citing PMID 19710929 (Wy14643-treated primary
human hepatocytes) and PMID 20110263 (HepG2 PPARalpha ChIP-chip with
GW7647). Neither abstract names FHL2, so the direction rests on the
Reactome curation and no fold change is used. Select free NCOA1 as
the one coactivator and pool the other listed cofactors as permissive.

PMID 10654935: FHL2 binds the androgen receptor in vitro and in vivo,
colocalizes with it in the nucleus and raises its activity in an
agonist- and AF-2-dependent manner. That evidence is from prostate
and heart, so the contact here acts only where eligible ligand-bound
receptor is present. Assume one FHL2 per receptor and that the pair
is withheld from RNF6 tagging, SRC-2 contact and SUMO transfer until
release, as l07_ncoa2 assumes for its own pairs. Stop at occupancy.
No androgen-dependent transcript is added, so the size of the
coactivation is unknown here and not zero.

Translation completion lumps rapid nuclear entry. Compare a PPARA
pulse at fixed receptor. Follow eligible receptor, tagged receptor
and SRC-2 pairs. Count one receptor and one FHL2 per pair.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l09_rnf6 import client as androgen_receptor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ReceptorHold(NucleosomeContact):
    source = (
        "PMID 10654935. Assume the SRC-2 basal 1/(U T) recruitment and "
        "2 T residence, for lack of a measured affinity."
    )


fhl2 = cell.stock(nucleus, "nuclear_fhl2", U)
pair = cell.stock(nucleus, "ar_fhl2", U)
engaged = cell.stock(cytosol, "fhl2_ribosomes", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("fhl2", ncoa1)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=fhl2).named("l04_translate_fhl2"),
    # Translation is the only source. The 10 T free lifetime is assumed.
    degradation(fhl2, 0.1 / T, source="Assume 10 T lifetime as for other free nuclear cofactors."),
    Access(pool=fhl2).named("l04_fhl2_access"),
    ReceptorHold(reader=fhl2, free=androgen_receptor, bound=pair).named("l04_fhl2_ar_hold"),
)
start.update({fhl2: 0 * U, pair: 0 * U, engaged: 0 * U})
