"""Q8IXN7 RHEA:40035. PMC2943312 supports ATP-dependent RIMKLA
ligation of N-acetylaspartate and glutamate with ADP production.
Restrict to the first ligation. PMID 2905618 frog retinal neurons
supports calcium-dependent release of newly formed NAAG. Borrow
that direction for an optional release-competent neural pulse.
Use only the extracellular product as FOLH1 and NAALAD2 substrate.
The shared NAA pool also supports ASPA. Vary the relative enzyme
cohorts by context without assuming equal neuronal and glial activity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l09_folh1 import peptide
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_aspa import naa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class NeuralLigation(Component):
    source = (
        "Assume separable 1 U midpoints with 1/T maximum and 1/T "
        "limiting release. Lump vesicular loading and fusion, using "
        "available calcium as a permissive signal without consumption. "
        "Count one aspartyl and one glutamyl unit per released NAAG."
    )
    enzyme: Stock = reads_amount(U)
    acetylated: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    secretion = parameter(1 / T, nonnegative=True)
    join = cycle(
        rate=turnover * enzyme * acetylated / (1 * U + acetylated)
             * amino / (1 * U + amino) * atp / (1 * U + atp),
        per_cycle=[spend(1, acetylated), spend(1, amino), form(1, internal),
                   move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    release = flow(source=internal, target=external,
                   rate=secretion * internal * signal / (1 * U + signal), publish_total=True)


active = cell.stock(cytosol, "active_rimkla", U)
inside = cell.stock(cytosol, "naag", U)
# RIMKLA (UniProt Q8IXN7, RHEA:40035) supplies the cytosol pool read by NeuralLigation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "RIMKLA", active, 0 * U / T,
    source='Optional neuronal RIMKLA cohort.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    NeuralLigation(enzyme=active, acetylated=naa, amino=glutamate, atp=atp_c, adp=adp_c,
                   pi=phosphate_c, internal=inside, external=peptide, signal=calcium),
    Access(pool=naa).named("cytosolic_naa_access"),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow ASPA mean lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, inside: 0 * U}
start.update(expression_birth.start)
