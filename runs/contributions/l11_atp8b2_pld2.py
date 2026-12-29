"""Follow the ATP8B2 tracer after crossing the plasma membrane.

P98198 PMID 25315773 human ATP8B2 phosphatidylcholine uptake.
PMID 9582313 human PLD2 hydrolysis. Assume the separate l05_atp8b2
outer pulse is a compatible native PC cohort once flipped. Keep it
distinct from Golgi-delivered l04_atp8b1 PC. At low total occupancy
the existing PLD2 hazard applies independently to each cohort.

Compare choline kinase and phosphatidate supply with and without
ATP8B2 delivery at fixed PI(4,5)P2, PLD2 and background ATP10A.
Include this extent in tracer loss along with any outward removal.
Count the same ATP, ADP and Pi only in the existing flippase step.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l01_pld2 import SurfaceHydrolysis, active
from runs.contributions.l05_atp8b2 import inner
from runs.contributions.l05_bdkrb2 import pa, pip2
from runs.contributions.l06_chkb import choline


route = SurfaceHydrolysis(active=active, substrate=inner, permissive=pip2,
                          backbone=pa, head=choline).named("atp8b2_pc_hydrolysis")
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
