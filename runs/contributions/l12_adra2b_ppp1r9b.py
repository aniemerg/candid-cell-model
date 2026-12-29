"""UPB-P18089-Q96SB3. Spinophilin holds agonist-bound alpha2B and damps Gi.

PMID 24114805 (De Fusco et al. 2014, Ann Neurol 75:77; two families,
transfected HeLa and COS cells). Neurotransmitter-activated alpha2B
adrenergic receptor binds spinophilin through its third intracellular
loop. A loop variant that loses this binding keeps surface location
and arrestin-dependent internalization and gives more adrenaline-
stimulated calcium signaling. The abstract places spinophilin in the
control of receptor and RGS protein interplay.

The cell had alpha2A and alpha2C but no alpha2B. Add an optional
surface alpha2B cohort with the l11_adra2c response law on the shared
noradrenaline and Gi2 pools. Mobile spinophilin of l01_spinophilin
binds only the agonist-bound receptor. A held receptor keeps its
ligand and drives no Gi2 exchange, the limiting case of the damping.

Another component sees less active Gi2 per bound receptor when
spinophilin is present, and less mobile spinophilin for actin and
PP1 when alpha2B is activated. Compare Gi2 exchange extent with and
without spinophilin at fixed receptor and noradrenaline. Removing
the hold stands for the loop variant. PKA marking of spinophilin
(l01_spinophilin) lowers the mobile pool and so also lifts the hold.
The calcium response, the RGS protein and arrestin are not modeled,
unknown here, not zero.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_spinophilin import free as spinophilin
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l08_net import external
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_adra2c import AlphaTwoC
from runs.contributions.l11_gpr171 import active as gi, gdp, gtp, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaTwoB(AlphaTwoC):
    source = (
        "P18089 Gi coupling. No alpha2B rate was found. Borrow the "
        "l11_adra2c values: 1 T binding and exchange at unit inputs "
        "and 2 T ligand dwell, with Gi2 as the available Gi isoform. "
        "Noradrenaline stands in for the adrenaline of PMID 24114805."
    )


class LoopHold(TransContact):
    source = (
        "PMID 24114805, qualitative. No affinity or rate was taken "
        "from it. One spinophilin per agonist-bound receptor, with "
        "1/(U T) capture and 2 T residence borrowed from "
        "l01_spinophilin contacts. Complete loss of Gi2 exchange on "
        "the held receptor is assumed, a replaceable limiting case."
    )


receptor, bound, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_adra2b", "noradrenaline_adra2b", "noradrenaline_adra2b_ppp1r9b",
))
parts: tuple[Component, ...] = (
    AlphaTwoB(peptide=external, free=receptor, bound=bound, ready=resting, active=gi,
              gtp=gtp, gdp=gdp).named("l12_adra2b_response"),
    LoopHold(receptor=bound, sites=spinophilin, occupied=held).named("l12_adra2b_ppp1r9b_hold"),
    Access(pool=receptor).named("l12_surface_adra2b_access"),
    Access(pool=bound).named("l12_noradrenaline_adra2b_access"),
    synthesis(receptor, 0 * U / T, source="Optional surface alpha2B pulse."),
    degradation(receptor, 0.05 / T, source="Borrow the free alpha2C surface lifetime of 20 T."),
)
# Bound and held each count one receptor and one noradrenaline. Held also
# counts one spinophilin. The held ligand returns only through release
# of spinophilin and then ligand detachment.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
