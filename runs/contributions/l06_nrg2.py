"""O14511 NRG2. Two isoforms split between the ERBB3 and ERBB4 routes.

PMID 9168115 (Carraway et al. 1997, Nature): the EGF-like domain of
neuregulin-2 binds both ERBB3 and ERBB4 and gives receptor
phosphorylation profiles different from NRG1. PMID 9168114 (Chang et
al. 1997, Nature; cell lines with defined ERBB combinations): splicing
in the EGF-like domain gives alpha and beta isoforms, and signaling
needs ERBB3 and/or ERBB4. PMID 12466964 (Hobbs et al. 2002, Oncogene):
both NRG2-alpha and NRG2-beta stimulate ERBB3 tyrosine phosphorylation,
and NRG2-beta but not NRG2-alpha stimulates ERBB4 phosphorylation.

The cell had NRG1 on ERBB3 and ERBB4 (l01_erbb3, l07_nrg1) and NRG3 on
ERBB4 (l12_nrg3). Add NRG2 as two soluble ectodomain pools. Either
isoform takes one surface ERBB3 with one HER2 writer, is marked with one
ATP and docks class IA PI3K, as NRG1 does. Only the beta isoform engages
and marks ERBB4. So the isoform ratio decides how much of an NRG2 pulse
ends in ERBB3-PI3K lipid output and how much holds ERBB4 away from NRG1
and NRG3, and both draw on the HER2 and PI3K that NRG1 uses.

No ligand by default. Compare PIP3, NRG3-bound ERBB4 and NRG1-bound
ERBB3 for equal alpha and beta pulses. Each state holds one ligand.
Precursor shedding, the alpha isoform on ERBB4 without activation, and
the nucleolar annotation are not resolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_erbb3 import receptor as erbb3
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_nrg3 import NeuregulinContact, receptor as erbb4
from runs.contributions.l12_pdgfra import EffectorBinding, free as pi3k
from runs.contributions.l12_ptpn18 import free as her2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Nrg2Her3(Component):
    source = (
        "PMIDs 9168115 and 12466964 for ERBB3 activation by both "
        "isoforms. No rate is transcribed. Borrow the NRG1 route of "
        "l01_erbb3 unchanged: 1/(U U T) ligand, ERBB3 and HER2 "
        "encounter, 1/T separation before marking, 1/(U T) marking at "
        "unit ATP and 1/(U U T) lipid conversion by docked PI3K. Equal "
        "efficacy of alpha and beta on ERBB3 is an assumption. l01_erbb3 "
        "owns the policies for surface ERBB3 and for HER2."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    conversion = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * ligand * receptor * writer,
                 per_cycle=[spend(1, ligand), spend(1, writer), move(1, receptor, pair)])
    separate = cycle(rate=release * pair,
                     per_cycle=[form(1, ligand), form(1, writer), move(1, pair, receptor)])
    mark = cycle(rate=activation * pair * atp,
                 per_cycle=[move(1, pair, marked), move(1, atp, adp)], publish_extent=True)
    signal = cycle(rate=conversion * bound * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


class Nrg2BetaFour(NeuregulinContact):
    source = (
        "PMID 12466964: NRG2-beta, not NRG2-alpha, stimulates ERBB4 "
        "phosphorylation. Borrow the NRG3 contact, 2 T dwell and 0.25/T "
        "single tail mark at unit ATP, as l07_nrg1 does for NRG1."
    )


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
ligands: dict[str, Stock] = {}
for isoform in ("alpha", "beta"):
    ligand, pair, marked, bound = (
        cell.stock(cytosol, name, U) for name in (
            "outside_nrg2_" + isoform,
            "nrg2_" + isoform + "_her3_her2",
            "nrg2_" + isoform + "_pher3_her2",
            "nrg2_" + isoform + "_pher3_her2_pi3k",
        )
    )
    ligands[isoform] = ligand
    parts += (
        Nrg2Her3(ligand=ligand, receptor=erbb3, writer=her2, pair=pair, marked=marked,
                 bound=bound, lipid=pip2, product=pip3, atp=atp_c,
                 adp=adp_c).named("l06_nrg2_" + isoform + "_erbb3"),
        EffectorBinding(site=marked, free=pi3k, bound=bound).named("l06_nrg2_" + isoform + "_erbb3_pi3k"),
    )
    start.update({ligand: 0 * U, pair: 0 * U, marked: 0 * U, bound: 0 * U})

engaged = cell.stock(cytosol, "nrg2_beta_erbb4", U)
phospho = cell.stock(cytosol, "nrg2_beta_phospho_erbb4", U)
parts += (
    Nrg2BetaFour(ligand=ligands["beta"], receptor=erbb4, engaged=engaged, marked=phospho,
                 donor=atp_c, released=adp_c).named("l06_nrg2_beta_erbb4"),
    # The beta ectodomain is drawn by both receptor routes.
    Access(pool=ligands["beta"]).named("l06_outside_nrg2_beta_access"),
)
start.update({engaged: 0 * U, phospho: 0 * U})
