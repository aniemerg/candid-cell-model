"""R-HSA-5663252. Connect Golgi SREBP1 activation to clock repression.

PMID 17003504, mouse liver and upstream-region assays support opposing
SREBP1 and REV-ERBα effects on Elovl3. Supply 0.001 U accessible
promoter weight in a hepatic comparison with the adipocyte PPARγ2
promoter absent. No human phase or sex effect assigned. Use one
effective promoter state at a time, without claiming overlapping
motifs. Assume a paired heme-loaded NR1D1 footprint with one NCOR1
as at ARNTL. Corepressor stoichiometry at ELOVL3 is uncertain.

Compare equal sterol-sensitive SREBP1 supply with and without loaded
receptor. Both occupied states count once toward promoter weight and
twice toward their respective monomer totals. The active state supplies
the same ELOVL3 mRNA, so altered expression changes shared stearoyl-CoA
and malonyl-CoA demand through the existing ER elongase.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_nr1d1 as rev, l07_srebp1_release as s, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_pparg import message
from runs.nuclear_inventory import cell, nucleus


class HepaticElovlOutput(MNTTemplate):
    source = "PMID 17003504. Assume unit productive weight and rapid export for active templates."


site = cell.stock(nucleus, "hepatic_elovl3_available", U)
bound = cell.stock(nucleus, "elovl3_srebp1_dimer", U)
blocked = cell.stock(nucleus, "elovl3_holo_nr1d1_ncor1", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=site).named("hepatic_elovl3_access"),
    s.LdlrBinding(factor=s.active, site=site, bound=bound).named("elovl3_srebp1_binding"),
    rev.RevSilencing(holo=rev.loaded, corepressor=rev.ncor, promoter=site,
                     blocked=blocked).named("elovl3_rev_erb"),
    HepaticElovlOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                       available=bound, message=message),
)
start: dict[Stock, Quantity] = {site: 0 * U, bound: 0 * U, blocked: 0 * U}
