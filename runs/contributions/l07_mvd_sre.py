"""Sterol-responsive MVD renewal pulls mevalonate diphosphate on to IPP.

R-HSA-2426144 has SREBP1a or SREBP2 at the MVD promoter with no
NF-Y or Sp1 partner listed. PMID 18559965 (primary human skeletal
muscle cells, adenoviral mature SREBP-1a or -1c, expression arrays)
is its one reference. It measured an expression response and its
abstract reports no occupancy at this gene, so direct contact and
the SREBP2 alternative are Reactome inferences. Use one effective
dimer footprint for either type on one constitutively accessible
template, as for LSS. The pooled mature SREBP1 stock does not
resolve 1a from 1c, which may overstate the 1c share.

Compare mature SREBP1 or SREBP2 at fixed PMVK, ATP and mevalonate
5-phosphate. Induced message raises the existing effective MVD
supply in l10_pmvk. Follow mevalonate 5-diphosphate, the reverse
PMVK step that competes for it, and IPP delivery to IDI1 and FDPS.
Each decarboxylation still spends one ATP and releases one CO2 and
one phosphate. Count two mature chains per bound template. The
twofold supply ceiling is borrowed and assumed. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l10_pmvk as target, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_lss import SterolSupply
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebp1_release import LdlrBinding, active as first
from runs.contributions.l07_srebp2 import active as second
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


site = cell.stock(nucleus, "mvd_sre", U)
message = cell.stock(cytosol, "mvd_induced_mrna", U)
inactive = cell.stock(cytosol, "mvd_inactive_mrna", U)
supply, = (p for p in target.parts if isinstance(p, pt.Synthesis) and p.protein is target.mvd)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=site).named("l07_mvd_sre_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_mvd_induced_decay"),
    SterolSupply(supply=supply.produce, message=message).named("l07_mvd_induction"),
)
# Borrow the DHCR7 template scale and LDLR dimer capture rates for both factors.
start: dict[Stock, Quantity] = {site: 0.001 * U, message: 0 * U, inactive: 0 * U}
for label, factor in (("srebp1", first), ("srebp2", second)):
    bound = cell.stock(nucleus, "mvd_" + label + "_dimer", U)
    start[bound] = 0 * U
    parts += (
        LdlrBinding(factor=factor, site=site, bound=bound).named("l07_mvd_" + label + "_contact"),
        MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=bound, message=message).named("l07_mvd_" + label + "_output"),
    )
