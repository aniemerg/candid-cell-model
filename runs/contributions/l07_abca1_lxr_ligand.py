"""Oxysterol on the corepressor-held ABCA1 gene releases NCOR1 for output.

R-HSA-9024326, continued through R-HSA-9024334 and R-HSA-9029551
so that ligand does not merely hold the gene. PMID 10858438 (human
ABCA1 promoter, gel shift and reporter assays) placed an LXR:RXR
DR4 element near the start site and found sterol-dependent
activation. PMID 19481530 (HepG2 and THP-1 ChIP, synthetic agonist
GW3965) found NCoR, HDAC3 and GPS2 on the promoter without ligand
and released with it, with coactivator arriving. The Reactome
summation names 25-hydroxycholesterol as an endogenous ligand in
THP-1 macrophages. No affinity or rate is given.

Use the ER 25-hydroxycholesterol of l06_ch25h as the ligand and
assume fast exchange with the nucleoplasm. Other oxysterols have no
stock and are unknown, not zero. Start from the LXR alpha:NCOR1
held gene of l04_abca1_ppara. Ligand binds reversibly, then NCOR1
leaves and is not taken back while ligand stays. The open gene takes
the free NCOA1 already used on the PPARA route and feeds the same
induced ABCA1 message. LXR beta, RXR, GPS2, TBL1 and HDAC3 remain
implicit. EP300 recruitment by NCOA1 (R-HSA-9029561) is now in
l04_abca1_ep300, which reads the coactivated state built here.
All rates are borrowed unit-scale values with 2 T residence.

Compare a CH25H pulse with none at fixed LXR alpha and NCOR1. The
oxysterol is the limiting partner, shared with INSIG retention of
SCAP, OSBP transfer and INSIG2-dependent HMGCR loss. Freed NCOR1
returns to PPARA masking. Follow the induced message through SEC61,
COPII and surface ABCA1 to outward PC movement. Count one LXR alpha
and one 25HC in each liganded state, with one NCOR1 or one NCOA1
where named, and each gene copy once. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_abca1_ppara as gene, transcription as tx
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l06_ch25h import ligand
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class OxysterolContact(NucleosomeContact):
    source = "R-HSA-9024326. Assume 1/(U T) ligand binding to the held receptor and 2 T residence."


class CorepressorExit(Component):
    source = (
        "R-HSA-9024334, PMID 19481530 for direction. Assume 1 T loss of NCOR1 "
        "from the liganded gene and 2 T residence of the open gene, which then "
        "returns its receptor, ligand and a vacant template together."
    )
    liganded: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    exchange = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    leave = cycle(rate=exchange * liganded,
                  per_cycle=[move(1, liganded, opened), form(1, corepressor)], publish_extent=True)
    clear = cycle(rate=release * opened,
                  per_cycle=[spend(1, opened), form(1, receptor), form(1, sterol), form(1, vacant)])


liganded, opened, coactive = states = tuple(cell.stock(nucleus, key, U) for key in (
    "abca1_lxr_25hc_ncor1", "abca1_lxr_25hc", "abca1_lxr_25hc_ncoa1",
))
parts: tuple[Component, ...] = (
    OxysterolContact(reader=ligand, free=gene.repressed, bound=liganded).named("l07_abca1_oxysterol_contact"),
    RemodelerAccess(pool=liganded).named("l07_abca1_liganded_access"),
    CorepressorExit(liganded=liganded, opened=opened, corepressor=gene.ncor, receptor=gene.lxr,
                    sterol=ligand, vacant=gene.site).named("l07_abca1_corepressor_exit"),
    RemodelerAccess(pool=opened).named("l07_abca1_open_access"),
    Coactivation(reader=gene.ncoa1, free=opened, bound=coactive).named("l07_abca1_lxr_coactivate"),
    # Coactivator release here and the EP300 recruitment of
    # l04_abca1_ep300 both draw the coactivated promoter, so its one
    # policy sits here with the owner.
    RemodelerAccess(pool=coactive).named("l07_abca1_lxr_coactive_access"),
    gene.AbcaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=coactive, message=gene.message).named("l07_abca1_lxr_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
