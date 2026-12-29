"""R-HSA-2187330. PARP1 takes the nuclear SMAD3:SMAD4 trimer off DNA.

Lonn 2010 (PMID 21095583, proteomic screen and cell experiments)
finds PARP-1 as a Smad-interacting partner. PARP-1 ADP-ribosylates
Smad3 and Smad4 and dissociates Smad complexes from DNA, which
attenuates Smad-specific gene responses. No affinity, rate or
stoichiometry of transfer is given.

The binding alone has no measured consequence, so follow it through
the transfer it enables. Free nuclear PARP1 binds the promoter-free
SMAD3:SMAD4 trimer of l07_smad7_pai. The bound enzyme transfers one
ADP-ribose to SMAD3 and one to SMAD4 from the nuclear NAD of
l07_sirt1, leaving two nicotinamide, and is released intact. The
marked trimer cannot load the SERPINE1 footprint. A lumped hydrolase
step restores it and frees two ADP-ribose into the cytosolic pool
that ADPRM clears in l05_adprm.

The trimer is the partner that limits: PARP1 starts at 1 U and the
trimer exists only after TGF-beta receptor signalling. Trimer held
or marked here is lost to the SERPINE1 footprint, so less SERPINE1
message is made, and to CDK8 linker marking in l09_smad_linker. The
NAD drawn is lost to SIRT1 and the other nuclear deacylations that
share that pool.

Two ADP-ribose per trimer is the minimum reading of both proteins
being modified. Chain length, the second SMAD3 and PARP1
automodification are not assigned. The fixed reset rate absorbs the
abundance of PARG and the macrodomain hydrolases and the exit of
ADP-ribose from the nucleus. SMAD2 complexes are left out. The
promoter-bound trimer is reached only after it leaves DNA at its own
rate, which understates direct eviction.

PARP1 is a new stock: a constitutive nuclear enzyme held at an
illustrative 1 U by one supply and one loss. It is inert here until
a trimer appears. Compare SERPINE1 occupancy and nuclear NAD at
matched receptor input with PARP1 supply on and off. Count one PARP1
and one trimer per complex, two NAD in and two nicotinamide and two
ADP-ribose out per marked trimer. Implemented and parsed only, not
run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_sirt1 as sirt
from runs.contributions.l05_adprm import adpr
from runs.contributions.l07_smad7_pai import trimer
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SmadRibosylation(Component):
    source = (
        "PMID 21095583. All rates assumed or borrowed. One PARP1 per "
        "trimer with the 1/(U T) capture and 2 T residence used for "
        "other nuclear contacts. Borrow the SIRT1 NAD-dependent scale, "
        "0.5/(U T) per bound complex, for the paired transfer. Assume "
        "a 2 T mean life of the mark before hydrolysis."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    amide: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * enzyme * client,
                 per_cycle=[spend(1, enzyme), move(1, client, held)], publish_extent=True)
    unbind = cycle(rate=off * held,
                   per_cycle=[form(1, enzyme), move(1, held, client)])
    transfer = cycle(rate=activity * held * donor,
                     per_cycle=[move(1, held, marked), form(1, enzyme), spend(2, donor), form(2, amide)],
                     publish_extent=True)
    restore = cycle(rate=reset * marked,
                    per_cycle=[move(1, marked, client), form(2, sugar)], publish_extent=True)


parp1, held, marked = states = tuple(cell.stock(nucleus, key, U) for key in (
    "available_parp1", "parp1_smad3_smad4_trimer", "adp_ribosyl_smad3_smad4_trimer",
))
# The trimer and nuclear NAD each have one policy with their owners.
# PARP1 is declared here and is drawn by its loss and by binding, so
# its policy is here. The complex and the marked trimer are drawn only
# by this one component.
parts: tuple[Component, ...] = (
    synthesis(parp1, 0.05 * U / T, source="Assume balanced nuclear supply at 1 U."),
    degradation(parp1, 0.05 / T, source="Assume a 20 T free lifetime, as for other nuclear enzymes here."),
    Access(pool=parp1).named("l07b_parp1_access"),
    SmadRibosylation(enzyme=parp1, client=trimer, held=held, marked=marked, donor=sirt.nad,
                     amide=sirt.nicotinamide, sugar=adpr).named("l07b_parp1_smad_ribosylation"),
)
start: dict[Stock, Quantity] = {parp1: 1 * U, held: 0 * U, marked: 0 * U}
