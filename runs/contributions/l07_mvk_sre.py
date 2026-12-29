"""Sterol-responsive MVK renewal at the FPP-inhibited mevalonate entry.

R-HSA-2426157 assigns NF-Y and Sp1 with SREBP1a or SREBP2 at the
MVK promoter. PMID 18654640 (human hepatocyte line, ChIP with
tiling arrays) measured SREBP1 occupancy with both partners and no
order of arrival. SREBP2 was not assayed and is a Reactome
inference. Reuse the IDI1 concerted form with both alternatives on
one template. The pooled mature SREBP1 stock does not resolve 1a.

Compare mature SREBP1 or SREBP2 at fixed NF-Y, R-mevalonate, ATP
and FPP. Available Sp1 is an optional supplied pool, so the
promoter stays vacant without it. Induced message raises the
existing effective MVK supply in l10_mvk. More enzyme raises the
capacity only: FPP still competes with ATP at each site, so product
feedback and transcriptional induction act on the same step. Follow
mevalonate 5-phosphate to PMVK and the R-mevalonate remaining
from HMGCR. Each phosphorylation spends one ATP and keeps the C6
acid. Count one trimer, one Sp1, two mature chains and one
template per complex. The twofold supply ceiling is borrowed and
assumed. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l10_mvk as target
from runs.contributions.l07_idi1_sre import trifactor_response


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = trifactor_response("mvk", target.parts, target.active)
