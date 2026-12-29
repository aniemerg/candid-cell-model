"""Sterol-responsive renewal of the HMGCS1 that feeds HMG-CoA to HMGCR.

R-HSA-2426150. PMID 9604010 (human promoter, reporter assays) places
one inverted CCAAT box, two SREs and two Sp1 sites within 90 bp and
reports 3.5 to 5.8-fold sterol-dependent regulation pooled with the
squalene synthase promoter. Reuse the FDFT1 ordered form: one NF-Y
trimer, then a first and second dimer of one SREBP type. Sp1 is
assumed permissive and stays in the basal supply. PMID 9748295 (CHO
cells) supports equal activation by nuclear SREBP1a and SREBP2, so
both factors keep the borrowed LDLR contact rates. The pooled mature
SREBP1 stock does not resolve the weaker 1c. Mixed loading is left out.

Compare SREBP2 release at fixed acetyl-CoA and acetoacetyl-CoA. The
induced message raises the existing effective HMGCS1 supply. Follow
HMG-CoA to HMGCR and mevalonate, and to the HMGCLL1 lyase that
competes for it. Each condensation still spends one acetyl-CoA and
one acetoacetyl-CoA and frees one CoA. Count one trimer per primed,
single or double template and two or four mature chains. The twofold
supply ceiling is borrowed and assumed: the measured reporter range
is not a protein renewal rate. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l10_hmgcs1 as target
from runs.contributions.l07_fdft1 import paired_sre_response


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = paired_sre_response("hmgcs1", target.parts, target.hmgcs1)
