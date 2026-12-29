"""Sterol-responsive PMVK renewal on the reversible step before MVD.

R-HSA-2426156 assigns NF-Y and Sp1 with SREBP1a or SREBP2 at the
PMVK promoter. PMID 18654640 (human hepatocyte line, ChIP with
tiling arrays) measured SREBP1 occupancy with both partners and no
order of arrival. SREBP2 was not assayed and is a Reactome
inference. Reuse the IDI1 concerted form with both alternatives on
one template. The pooled mature SREBP1 stock does not resolve 1a.

Compare mature SREBP1 or SREBP2 at fixed NF-Y, ATP, ADP and
mevalonate 5-phosphate. Available Sp1 is an optional supplied pool,
so the promoter stays vacant without it. Induced message raises the
existing effective PMVK supply in l10_pmvk. The same enzyme carries
the forward and reverse transfer, so more PMVK speeds both and the
net gain in mevalonate 5-diphosphate depends on MVD removal and the
ADP present. Follow that intermediate to MVD and IPP. Each forward
event moves one terminal phosphate from ATP and each reverse event
returns it. Count one trimer, one Sp1, two mature chains and one
template per complex. The twofold supply ceiling is borrowed and
assumed. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l10_pmvk as target
from runs.contributions.l07_idi1_sre import trifactor_response


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = trifactor_response("pmvk", target.parts, target.pmvk)
