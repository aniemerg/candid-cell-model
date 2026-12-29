"""Calcium-loaded neurocalcin delta holds soluble tubulin dimers, so a
calcium rise lowers the dimers left for microtubule growth.

Implemented and parse-checked only. Not exercised in a run: no step,
import or simulation of this module has been performed, so nothing here
is demonstrated behaviour.

Evidence
--------
P61601 (UniProtKB 2026_04, NCALD): GO:0015631 enables tubulin binding
(IDA, PMID 11964161) and GO:0019722 involved_in calcium-mediated
signalling (IBA).

PMID 11964161 (Ivings, Pennington, Jenkins, Weiss, Burgoyne 2002,
Biochem J 363:599-608) is the IDA record: Ca2+-dependent binding
partners of neurocalcin delta identified from brain extracts by
affinity chromatography on immobilised neurocalcin delta and mass
spectrometry, with actin, clathrin and tubulin among them. Measured
here and used: the interaction with tubulin, and that it is
calcium-dependent - partners were retained in Ca2+ and recovered on
chelation. The study is a binding screen, so it gives no affinity, no
site on tubulin and no consequence for polymer; none is assumed.

Abundance, measured: 9.23e+04 total copies per cell in primary human
hepatocytes, estimated median of 3 (Niu et al., PMID 35579278, EV2 Tab3
row 4850). This cell has no copies-to-U scale, and the record gives
neither the myristoylated membrane fraction nor the calcium-bound
fraction, so the count is recorded here and the starting amount stays a
supplied input. What is unknown is the mapping and the active fraction,
not the abundance, which is measured; and hepatocyte copies are a
borrowed context for a sensor named for neurons.

What is coded
-------------
The limiting item is the calcium-loaded sensor. Apo NCALD takes calcium
from the exchangeable pool of l01_cardiac and only the loaded form holds
a tubulin dimer, drawn from the soluble alpha/beta pool of l06_ift74.
Both the calcium and the dimer are returned on release, and nothing is
destroyed.

What another component sees: the soluble dimer pool is the substrate of
every growth route in this cell - the BRSK1 capture of l05_brsk1, the
NME7 rings of l01_nme7, the centrosomal NEDD1 rings of l12_nedd1 and
l12_nedd1_plk, the spindle rings of l12b_fam29a_nedd1 and the IFT74
traffic of l06_ift74 - so holding dimers lowers all of them together,
and a calcium rise is what turns the hold on. The calcium debit is not
the point of the connection; the dimer accounting is.

Approximations, stated
----------------------
Assumed: three calcium ions per sensor, consumed in one effective
loading event whose rate is first-order in calcium. Neurocalcin delta
is an EF-hand calcium sensor of the recoverin family with its first
EF-hand non-functional, which is where the three comes from; it is
borrowed family structure, not a measurement on this protein, and the
single event stands in for sequential filling rate-limited by the first
site. Replacing it needs per-site constants.

Assumed: one tubulin dimer per loaded sensor, the 1/(U T) encounter
scale used throughout this cell and a 0.5/T release, a 2 T hold borrowed
from the dwell of l01_nme7. The record supports direction and calcium
dependence only. The hold absorbs whether the sensor binds free dimers
or the polymer lattice end: PMID 11964161 pulled tubulin from an extract
and does not distinguish them, and only the free dimer is tracked here,
which is the conservative choice, since holding lattice would instead
depolymerise.

Assumed: the loaded sensor holds dimers with no myristoyl-switch
membrane step in between. In the family, calcium loading extrudes the
myristoyl group and moves the sensor to membranes, which could as well
take it away from soluble tubulin; the screen was done on detergent
extracts and cannot settle it, so no membrane partition is modelled.

Unknown, not zero: no NCALD by default, as above, and no apo sensor is
synthesised or degraded here. Nothing else in this cell owns the
protein, so adding turnover for it would be the next step rather than a
duplicate.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SensorLoading(Component):
    source = (
        "PMID 11964161: neurocalcin delta binds its partners in calcium "
        "and releases them on chelation. Three sites per sensor, "
        "borrowed from the non-functional first EF-hand of the recoverin "
        "family, filled in one effective event at the 1/(U T) encounter "
        "scale with a 2 T loaded lifetime. Rate-limiting site and "
        "cooperativity are absorbed into that one event."
    )
    apo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ion: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    load = cycle(
        rate=binding * apo * ion,
        per_cycle=[move(1, apo, loaded), spend(3, ion)],
        publish_extent=True,
    )
    unload = cycle(
        rate=off * loaded,
        per_cycle=[move(1, loaded, apo), form(3, ion)],
    )


class TubulinHold(Component):
    source = (
        "PMID 11964161: tubulin is retained on immobilised neurocalcin "
        "delta in calcium. One free alpha/beta dimer per loaded sensor "
        "and a 2 T hold, both assumed; the screen reports no affinity "
        "and no site. The sensor is returned on release, so it is held, "
        "not consumed, and no dimer is destroyed."
    )
    loaded: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    hold = cycle(
        rate=association * loaded * dimers,
        per_cycle=[spend(1, loaded), spend(1, dimers), form(1, held)],
        publish_extent=True,
    )
    release = cycle(
        rate=off * held,
        per_cycle=[spend(1, held), form(1, loaded), form(1, dimers)],
    )


apo = cell.stock(cytosol, "apo_ncald", U)
loaded = cell.stock(cytosol, "calcium_loaded_ncald", U)
held = cell.stock(cytosol, "ncald_tubulin_dimer", U)
# The exchangeable calcium pool keeps its one policy in l10_serca and the
# soluble dimers theirs in l06_ift74. The loaded sensor is drawn both by
# its own unloading and by the tubulin hold, so its single policy sits
# here with its declaration.
parts: tuple[Component, ...] = (
    SensorLoading(apo=apo, loaded=loaded, ion=calcium).named("l12b_ncald_loading"),
    Access(pool=loaded).named("calcium_loaded_ncald_access"),
    TubulinHold(loaded=loaded, dimers=soluble, held=held).named("l12b_ncald_tubulin_hold"),
)
# At a fixed sensor cohort, compare the soluble dimers and the growth
# routes above at low and raised exchangeable calcium. Apo plus loaded
# plus held counts the sensor, three ions return per unloading, and every
# held dimer comes back to the soluble pool.
start: dict[Stock, Quantity] = {apo: 0 * U, loaded: 0 * U, held: 0 * U}
