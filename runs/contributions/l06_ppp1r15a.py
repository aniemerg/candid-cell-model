"""CPX-4562 and PMID 26095357 support the 1:1 PPP1CA:GADD34 pair.
Use metal-loaded catalytic subunits as in l07_shoc2 with two retained
ions. PMID 25774600 reconstituted phosphatase specificity motivates
one additional G-actin for selective eIF2alpha dephosphorylation.
Represent that monomer by available ACTB. No dephosphorylation of
eIF2B-bound substrate until dissociation.

Keep the separate released PP1 pulse in l01_hri absent to isolate this
specific route. Each cut frees one phosphate and returns eIF2-GDP for
exchange. Count PP1 in both assembled states, ACTB only in the ternary
state. Assembly competes with SHOC2 formation and HSPB1 capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_hri as hri
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SelectivePP1(Component):
    source = (
        "Assume sequential assembly at unit encounters and 2 T mean "
        "residence for each contact. Borrow l01_hri hydrolysis scale "
        "with buffered water. Assembled regulator protected."
    )
    regulator: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=binding * regulator * core, per_cycle=[move(1, regulator, pair), spend(1, core)])
    split = cycle(rate=off * pair, per_cycle=[move(1, pair, regulator), form(1, core)])
    assemble = cycle(rate=binding * pair * actin, per_cycle=[move(1, pair, active), spend(1, actin)])
    detach = cycle(rate=off * active, per_cycle=[move(1, active, pair), form(1, actin)])
    erase = cycle(rate=hri.response.hydrolysis * active * substrate,
                  per_cycle=[move(1, substrate, product), form(1, phosphate)], publish_extent=True)


free, pair, active = (cell.stock(cytosol, key, U) for key in (
    "available_ppp1r15a", "ppp1ca_ppp1r15a", "ppp1ca_ppp1r15a_actb",
))
parts: tuple[Component, ...] = (
    SelectivePP1(regulator=free, core=ppp1ca, pair=pair, actin=actb_protein, active=active,
                 substrate=hri.phospho, product=hri.spent, phosphate=hri.phosphate_c),
    Access(pool=free).named("ppp1r15a_access"),
    Access(pool=pair).named("ppp1r15a_pp1_access"),
    synthesis(free, 0 * U / T, source="Conditional regulator input with no assumed induction."),
    degradation(free, 0.1 / T, source="Borrow HRI active lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U, active: 0 * U}
