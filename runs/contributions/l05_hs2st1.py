"""Heparan and chondroitin acceptor sites compete for shared Golgi PAPS.

R03 Q7LGA3 GO:0004394 row 505254 (ISS). PMC4036349, recombinant
2-O-sulfotransferase with defined oligosaccharides, motivates choosing
accessible iduronate in an N-sulfated context. Count only those sites,
without treating every uronic acid as eligible. UniProt CHST3_HUMAN
(PMID 9714738) assigns GalNAc 6-O-sulfation on chondroitin.

Use the same illustrative low-occupancy law and 1/T conversion at unit
enzyme and donor for both site types as l02_gal3st1. One U counts one
site throughout. Omit polymer length, transport and PAP inhibition.
Compare equal chondroitin pulses with and without available heparan sites.
Include both glycan products alongside sulfatide and sulfated protein
when balancing PAP release against PAPS consumed.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis

hs2st1 = cell.stock(cytosol, "golgi_hs2st1", U)
chst3 = cell.stock(cytosol, "golgi_chst3", U)
heparan = cell.stock(cytosol, "golgi_heparan_iduronate_sites", U)
modified_hs = cell.stock(cytosol, "golgi_heparan_iduronate_2s", U)
chondroitin = cell.stock(cytosol, "golgi_chondroitin_galnac_sites", U)
modified_cs = cell.stock(cytosol, "golgi_chondroitin_galnac_6s", U)
heparan_transfer = Sulfation(
    active=hs2st1, donor=paps, spent=pap, acceptor=heparan, product=modified_hs,
).named("hs2st1")
chondroitin_transfer = Sulfation(
    active=chst3, donor=paps, spent=pap, acceptor=chondroitin, product=modified_cs,
).named("chst3")
parts: tuple[Component, ...] = (heparan_transfer, chondroitin_transfer, *(
    rule for enzyme in (hs2st1, chst3) for rule in (
        synthesis(enzyme, 0.02 * U / T, source="Assume balanced Golgi delivery at 1 U."),
        degradation(enzyme, 0.02 / T, source="Borrow illustrative GAL3ST1 residence time of 50 T."),
    )
))
# Only explicitly supplied site cohorts. No inference about background glycans.
start: dict[Stock, Quantity] = {
    hs2st1: 1 * U, chst3: 1 * U, heparan: 0 * U, modified_hs: 0 * U,
    chondroitin: 0 * U, modified_cs: 0 * U,
}
