"""OPM-Q04771-O15198. PMC24242 reports ALK2-dependent Smad8
phosphorylation and Smad4 association. Transfer to human SMAD9
using the BMP9-responsive receptor complex in l03_acvr2a as an
optional input (grouped Smad1/5/8 readout, PMID 35177083). This
does not establish isolated enzyme kinetics or site assignments.

With a nuclear dephosphorylated SMAD9 pulse compare SMAD1 trimer
availability with and without receptor activity. RANBP3L export
supplies substrate. Count two SMAD9 and one shared SMAD4 per
trimer, two ATP to ADP per newly marked monomer. Leave phosphate
on returned monomers since PMID 16931515 tested SMAD1 reset.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_acvr2a import activated, atp_c, adp_c
from runs.contributions.l07_smad import smad4
from runs.contributions.l08_ranbp3l import nine_free
from runs.contributions.l09_smad5 import SMAD5Response
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


marked = cell.stock(cytosol, "dual_phospho_smad9", U)
trimer = cell.stock(nucleus, "smad9_smad4_trimer", U)
# Borrow the entire SMAD5 pulse approximation including 0.5/(U² T)
# writing, 1/(U² T) assembly with entry and 2 T nuclear residence.
parts: tuple[Component, ...] = (
    SMAD5Response(receptor=activated, resting=nine_free, marked=marked,
                  partner=smad4, trimer=trimer, atp=atp_c, adp=adp_c).named("smad9_response"),
    # Marked SMAD9 is also held at the envelope in l05_tmem53. One policy, owned here.
    Access(pool=marked).named("l07_phospho_smad9_access"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, trimer: 0 * U}
