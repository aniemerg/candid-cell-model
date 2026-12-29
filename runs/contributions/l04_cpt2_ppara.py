"""R-HSA-1989773, PMID 19710929. Represent an inducible fraction
of human hepatic CPT2. Select shared unmodified NCOA1 and NCOA2
as alternatives with equal weight at a PPARA:RXR footprint. Assume
ligand, RXR and other cofactors permissive. Allocate 0.001 U from
background Pol II. Processing and export folded into template output.

Compare p160 partition with matched PPARA and G6PC1 sites. Follow
matrix CPT2, carnitine return and acyl-CoA available to VLCAD.
Count one receptor at each occupied site and one p160 in its named
state. Preserve l03_cpt2_reverse basal delivery and loss informed by
nondividing hepatocyte half-lives. No change to carrier supply.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l03_cpt2_reverse as shuttle, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_chd6 import NqoSupply
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l07_ncoa1 import free
from runs.contributions.l07_ncoa2 import states
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Cpt2Response(NqoSupply):
    source = "Assume 0.001 U midpoint and up to twofold delivery including translation and matrix import."


site, bound, first, second = nuclear = tuple(cell.stock(nucleus, "cpt2_" + k, U)
                                             for k in ("ppre", "ppara_rxr", "ppara_ncoa1", "ppara_ncoa2"))
message = cell.stock(cytosol, "cpt2_induced_mrna", U)
inactive = cell.stock(cytosol, "cpt2_inactive_mrna", U)
supply, = (p for p in shuttle.parts if isinstance(p, pt.Synthesis) and p.protein.key == shuttle.cpt2.key)
parts: tuple[Component, ...] = (
    # Borrow CPT1A promoter and coactivator encounter rates for both p160 contacts.
    CptSite(free=receptor, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("cpt2_site"),
    Access(pool=bound).named("cpt2_site_access"),
    *(part for factor, held, key in ((free, first, "cpt2_ncoa1"), (states[0], second, "cpt2_ncoa2")) for part in (
        Coactivation(reader=factor, free=bound, bound=held).named(key),
        MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=held, message=message).named(key + "_output"),
    )),
    tr.MessageDecay(message=message, inactive=inactive).named("cpt2_decay"),
    Cpt2Response(supply=supply.produce, message=message),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, message, inactive)}
