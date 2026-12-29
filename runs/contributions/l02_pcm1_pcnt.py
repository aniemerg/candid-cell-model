"""OPR-Q15154-O95613. PCM1 satellites carry pericentrin to the core,
so PCM1 supply sets how many core PCNT sites exist.

PMID 12403812 (Dammermann and Merdes 2002, J Cell Biol; antibody
injection, deletion mutants and siRNA in cultured cells), the paper
l06_pcm1_supply already builds on: blocking PCM-1 lowers centrosomal
centrin, pericentrin and ninein and disrupts radial microtubule
organization, and inhibiting dynactin does the same. That is the
physiological step behind the signed edge: pericentrin reaches the
centrosome on PCM1 satellites, which the earlier work showed move
along microtubules toward minus ends. The edge's own records are
interaction entries from HINT, IntAct, HPRD and SIGNOR, which cannot
by themselves give a step, a context or a rate.

Coded here: one soluble pericentrin binds one vacant PCM1 satellite
site of l12_c2cd3_capture, and the loaded satellite delivers it as
one core PCNT site of l01_pcnt_cep131, returning the site. The core
site pool had two spenders and no allocation policy; one is added
with its owner.

What changes downstream of PCNT: core sites are what CEP290 and then
CEP131 install on in l01_pcnt_cep131, and what l12_pcnt_nin pairs
with CEP215 before recruiting ninein and anchoring an astral end. So
more PCM1, or more pericentrin, means more of both, and satellites
loaded with pericentrin are not available to the C2CD3, OFD1, BBS4,
TPGS1 and CFAP53 cargo routes that share the same sites.

Not coded again: the dynein and dynactin dependence, which
l06_pcm1_supply already carries in the clustering step that makes a
vacant site, so the trip here adds no second motor requirement; and
centrin and ninein, whose centrosomal loss in the same paper has no
counterpart pool reached this way. Assumed: one pericentrin per site,
1/(U T) encounter with 2 T residence, and a 1 T delivery, the scales
the satellite cargo modules use. Hepatocyte PCNT 8.6e3 copies per
cell (PMID 35579278, EV2 Tab3 row 2867) is a whole-cell total and is
not mapped to U. Pericentrin is absent by default.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_pcnt_cep131 import site
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_c2cd3_capture import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SatelliteCarriage(Component):
    source = (
        "PMID 12403812 PCM-1-dependent centrosomal pericentrin. Assume "
        "one pericentrin per vacant satellite site, 1/(U T) encounter "
        "and 2 T residence as the other satellite cargo routes assume, "
        "and a 1 T delivery that returns the site. No rate measured."
    )
    cargo: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    load = cycle(rate=association * cargo * vacant,
                 per_cycle=[move(1, vacant, loaded), spend(1, cargo)])
    unload = cycle(rate=off * loaded,
                   per_cycle=[move(1, loaded, vacant), form(1, cargo)])
    deliver = cycle(rate=transit * loaded,
                    per_cycle=[spend(1, loaded), form(1, core), form(1, vacant)],
                    publish_extent=True)


pcnt, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "soluble_pcnt", "satellite_pcm1_pcnt",
))
parts: tuple[Component, ...] = (
    Access(pool=pcnt).named("l02_soluble_pcnt_access"),
    Access(pool=loaded).named("l02_satellite_pcnt_access"),
    SatelliteCarriage(cargo=pcnt, vacant=slots, loaded=loaded,
                      core=site).named("l02_pcm1_pcnt_carriage"),
    synthesis(pcnt, 0 * U / T, source="Conditional soluble pericentrin supply. Assumed."),
    degradation(pcnt, 0.05 / T, source="Assume a 20 T soluble lifetime. Not measured."),
)
# Loaded counts one PCM1 site and one pericentrin; a delivered core site
# counts the pericentrin only. Vary pericentrin at matched PCM1 and
# compare CEP290 installation with ninein anchoring.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
