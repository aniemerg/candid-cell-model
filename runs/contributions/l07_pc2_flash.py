"""A PC2-containing PRC1 can hold FLASH during SUMO1 transfer.

R-HSA-3927824, PMID 19615980. PC2 is CBX4. Choose the assembled
RNF2:PCGF4:CBX4:PHC2 cohort in CPX-7546. Access by that particular
assembly is hypothetical. No SUMO activity assigned to other CBX
paralogs or to RNF2. Hepatocyte CBX8 copies cannot scale active CBX4.
Use K1813 on the same FLASH cohort as PIAS1 and PIAS4, with SENP1
editing already in l07_flash.

Compare 0 and 0.5 U soluble FLASH with CPX-7546 present. Assume one
client contact transiently excludes H2A writing and disassembly.
Count held once toward FLASH and every PRC1 subunit. Release by
transfer consumes one charged UBC9, returns one free UBC9 and adds
one SUMO1 to FLASH. Abort consumes neither donor nor substrate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_prc7546 import active
from runs.contributions.l07_flash import FlashConjugation, FlashContact, available, tagged
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free
from runs.nuclear_inventory import cell, nucleus


class Pc2Contact(FlashContact):
    source = "R-HSA-3927824. Assume PIAS1-like FLASH capture at 1/(U T) and 2 T mean dwell."


class Pc2Transfer(FlashConjugation):
    source = "PMID 19615980. Borrow PIAS1 transfer scale 1/(U T) per occupied complex."


held = cell.stock(nucleus, "prc1_7546_flash", U)
start: dict[Stock, Quantity] = {held: 0 * U}
parts: tuple[Component, ...] = (
    Pc2Contact(scaffold=active, partner=available, assembled=held),
    Pc2Transfer(bound=held, marked=tagged, ligase=active, loaded=charged, spent=free),
    RemodelerAccess(pool=active).named("prc7546_flash_access"),
    RemodelerAccess(pool=held).named("prc7546_flash_release_access"),
)
