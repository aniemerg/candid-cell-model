"""MAR11443. PMID 1156402 observed exchange of phenylpyruvate
with pyruvate in isolated mitochondria. Assign this mode to the
existing mature human MPC1:MPC2 as in l03_bckdh_c4. Pair each
GEM symport with opposite pyruvate symport, cancelling proton
transfer. Leave unpaired proton-driven pyruvate entry to l03_pdk4.
Assume its low-load exchange approximation also applies to this
minor substrate. No independent phenylpyruvate gradient flux.

At fixed TAT supply compare GOT2 Phe formation and PDH substrate
availability across matrix pyruvate pulses. Each net C9 movement
countermoves one C3. Include both Phe pools and both keto acids
when following the aromatic skeleton through transamination.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_bckdh_c4 import KetoacidExchange, matrix_pyruvate, mpc, pyruvate
from runs.contributions.l03_got2_phe import keto
from runs.contributions.l05_tat_phe import phenylpyruvate
from runs.contributions.l09_turnover import Access


parts: tuple[Component, ...] = (
    KetoacidExchange(sites=mpc, left=phenylpyruvate, cosubstrate=matrix_pyruvate,
                     right=keto, coproduct=pyruvate).named("mpc_phenylpyruvate"),
    Access(pool=phenylpyruvate).named("cytosolic_phenylpyruvate_access"),
    Access(pool=keto).named("matrix_phenylpyruvate_access"),
)
start: dict[Stock, Quantity] = {}
