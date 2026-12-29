"""An epithelial SNAI2 allocation shares the existing SNAI2 RNA route.

Q9UKW6. PMID 23086238 reports mammary epithelial expression data
and promoter binding and reporter evidence for SNAI2 repression.
Use this direct target instead of conflating parotid PSP with PSPH.
Assume one competent ELF5 footprint silences the mammary-responsive
fraction. Use only this context with the neural border SNAI2 site
input off. Existing export, ribosomes, nuclear import and CDH1
machinery receive the same transcript, without extra processing flows.

Compare 0.001 U mammary sites with and without ELF5 at matched AJUBA.
Follow SNAI2 message, AJUBA capture and CDH1 output. Include bound
in both regulatory site and ELF5 totals. No cell state switch modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_snai2_expression import transcript
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class MammarySnaiOutput(MNTTemplate):
    source = "PMID 23086238. Borrow unoccupied MNT template weight for nuclear RNA completion."


elf5, site, silent = (
    cell.stock(nucleus, k, U) for k in ("available_elf5", "snai2_mammary_site", "snai2_elf5")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (elf5, site, silent)}
parts: tuple[Component, ...] = (
    pt.synthesis(elf5, 0 * U / T, source="Optional mammary epithelial ELF5 supply."),
    pt.degradation(elf5, 0.1 / T, source="Borrow free ZIC1 10 T lifetime."),
    RemodelerAccess(pool=elf5).named("elf5_access"),
    PromoterBinding(free=elf5, vacant=site, bound=silent, opened=ac.opened, closed=ac.closed).named("elf5_site"),
    MammarySnaiOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=site, message=transcript),
)
