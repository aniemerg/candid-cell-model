"""R-HSA-1989757 and PMID 19710929. Select a hepatic PPARA
increment with permissive RXR and NCOA2. Use l04_fabp1_ppara
occupancy at up to 0.001 U background site weight. Count one
receptor per occupied site and one shared NCOA2 when coactivated.
Borrow the NQO1 effective translation function, 0.001 U RNA for
half the maximum increment of one basal supply. Include rapid
insertion and maturation at the ER. Retain l01_fads1 active loss.

Compare fixed DGLA-CoA and LPC inputs with variable site supply.
Follow coactivator access at CPT2 and arachidonoyl-PC formation.
Count one C20 chain across DGLA-CoA, activated arachidonate and
its PC product, including alternative exits. No added lipid input.
"""
from cellmodel import Component, Quantity, Stock
from runs import protein_turnover as pt
from runs.contributions import l01_fads1 as er
from runs.contributions.l04_fabp1_ppara import responsive_locus
from runs.contributions.l07_ncoa2 import states


supply, = (p for p in er.parts if isinstance(p, pt.Synthesis) and p.protein.key == er.fads1.key)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, site, message = responsive_locus("fads1", states[0], er.fads1, supply)
