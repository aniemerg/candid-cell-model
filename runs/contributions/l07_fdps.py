"""Inducible FPP delivery to the FDFT1 and GGPS1 branches.

R-HSA-2426147. Select the SREBP2 alternative with NF-Y. PMID
19056481 discusses conserved FDPS regulatory elements. Use one
effective SRE3 dimer contact after trimer recruitment and absorb
basal promoter context into the existing cytosolic enzyme supply.
Borrow SC5D occupancy rates and induction ceiling for comparison.

At matched DMAPP and IPP compare increased nuclear SREBP2 with
fixed FPP demand. Follow geranyl diphosphate and FPP in the shared
product-inhibited pathway. Count one trimer and two SREBP2 chains
per productive site. One DMAPP and two IPP yield FPP and two PPi
through the existing FDPS reactions. No separate FPP source.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l10_fdps as target
from runs.contributions.l07_sc5d import nfy_response


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = nfy_response("fdps", target.parts, target.active)
