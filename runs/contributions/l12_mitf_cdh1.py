"""R-HSA-9926495, PMIDs 11818451, 33438577 and 25803486.
Borrow positive regulation from binding and reporter studies. Collapse
promoter and intronic contacts to one effective footprint in a permissive
MITF-M context. Compare CDH1 RNA and PMEL occupancy across nuclear
MITF availability at matched ZEB2. Count each occupied site once in
the CDH1 total and once in the nuclear MITF dimer balance.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_zeb2 as cdh, transcription as tx
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_mitf import free
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.nuclear_inventory import cell, nucleus


class MitfContact(PromoterBinding):
    source = "Assume 1/(U T) association and 0.5/T release as for ARID1A on CDH1."


class MitfOutput(OccupiedCadherin):
    source = "Borrow the illustrative twofold CDH1 weight from ARID1A, conditional on accessible chromatin."


bound = cell.stock(nucleus, "cdh1_mitf_m", U)
parts: tuple[Component, ...] = (
    MitfContact(free=free, vacant=cdh.vacant, bound=bound,
                opened=ac.opened, closed=ac.closed).named("mitf_cdh1_binding"),
    MitfOutput(bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
               actb=tx.actb_available, aldh2=tx.aldh2_available, rna=cdh.rna).named("mitf_cdh1_output"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
