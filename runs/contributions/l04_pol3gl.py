"""Compete for common Pol III material and the same tRNA templates.

CPX-7482 roster versus CPX-2393. Pool the remaining subunits as one
assembly set. Genome-wide ChIP (PMID 24107381) supports overlapping
targets. Use identical loading and completion defaults for both forms.
A closed core inventory starts entirely in the existing G enzyme. Only
idle enzymes enter renewal, lumping disassembly and subunit recovery.
No direct exchange during transcription. Hypothetical 10 T mean renewal
is slow relative to the 0.5 T transcription cycle. Reassembly uses the
existing unit association scale. Net synthesis and loss of these stable
sets are neglected over the short run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import accessibility as ac
from runs.contributions import l07_pol3 as pol
from runs.nuclear_inventory import cell, nucleus


class PolIIIAllocation(Component):
    source = "CPX-7482. Allow up to two pool equivalents per T across competing exits."
    available: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(available, capacity=ceiling * available, grant=proportional)


class PolIIIAssembly(Component):
    source = "CPX-7482 and CPX-2393. Each enzyme uses one mutually exclusive subunit."
    core: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    renewal = parameter(0.1 / T, nonnegative=True)
    assemble = cycle(
        rate=association * core * subunit,
        per_cycle=[spend(1, core), spend(1, subunit), form(1, enzyme)],
    )
    recover = cycle(
        rate=renewal * enzyme,
        per_cycle=[spend(1, enzyme), form(1, core), form(1, subunit)],
    )


class AlternativePolIII(pol.PolIIITranscription):
    source = "CPX-7482. Use the same templates and pre-tRNA destination as POLR3G."


core = cell.stock(nucleus, "pol3_shared_sets", U)
g = cell.stock(nucleus, "polr3g_subunit", U)
gl = cell.stock(nucleus, "polr3gl_subunit", U)
free = cell.stock(nucleus, "free_pol_iii_gl", U)
engaged = cell.stock(nucleus, "engaged_pol_iii_gl", U)
writer = AlternativePolIII(
    free=free, template=pol.template, engaged=engaged, opened=ac.opened, closed=ac.closed,
    precursor=pol.pre_trna,
)
parts: tuple[Component, ...] = (
    writer,
    PolIIIAssembly(core=core, subunit=g, enzyme=pol.pol3g).named("assemble_pol3g"),
    PolIIIAssembly(core=core, subunit=gl, enzyme=free).named("assemble_pol3gl"),
    *(PolIIIAllocation(available=s).named(name) for s, name in (
        (core, "pol3_sets"), (pol.template, "pol3_templates"),
        (pol.pol3g, "pol3g_access"), (free, "pol3gl_access"),
    )),
)
# Spare GL equals half the original G cohort. No spare G at the start.
start: dict[Stock, Quantity] = {core: 0 * U, g: 0 * U, gl: 0.5 * U, free: 0 * U, engaged: 0 * U}
