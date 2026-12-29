"""Resolve S44 activation before RRN3 can support Pol I initiation.

OPM-O96020-Q9NYV6. PMC359396 reports phosphorylation by isolated
cyclin E-CDK2 and S44 dependence of mammalian TIF-IA activity.
Use CDK2 as catalyst and the optional E2 complex as one possible
cyclin E partner (PMID 9858585), without inferring E2 specificity.
Restrict to a permissive S199 background. Treat the existing competent
pool as already S44-positive. Do not assign an upstream mTOR reaction.

Reallocate a portion of l04_rrn3.free to precursor at fixed total
CDK2 and compare free E2 inputs. Follow RRN3-SL1 recruitment and
UBTF priming as E1 and E2 compete for CDK2. Count one phosphate
on each newly eligible RRN3 through all polymerase-bound states.
S635 phosphorylation adds a second mark and excludes SL1 again.
No S44 phosphatase during the short activation pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_rrn3 import free
from runs.contributions.l05_ccne2 import bound, atp_c, adp_c
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.nuclear_inventory import cell, nucleus


class Rrn3Activation(MitfKinase):
    source = "Assume 1/(U² T) transfer on the nuclear CDK2-UBTF scale and rapid ATP exchange."


precursor = cell.stock(nucleus, "rrn3_unmarked_s44", U)
parts: tuple[Component, ...] = (
    Rrn3Activation(enzyme=bound, before=precursor, after=free, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {precursor: 0 * U}
