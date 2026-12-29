"""R-HSA-264678. LCAT binds nascent discoidal HDL and matures it.

PMID 9829992 (Adimoolam 1998, purified human LCAT): wild type LCAT
binds reconstituted HDL with Kd 2.3e-7 M by calorimetry and surface
plasmon resonance, and a mutant that still binds can fail because
activation by apoA-I is lost. P04180, EC 2.3.1.43: LCAT moves the
sn-2 acyl chain of phosphatidylcholine to cholesterol, giving a
cholesteryl ester and a 1-acyl lysophosphatidylcholine.

The nascent particles of l04_apoa1_ppara and the cholesterol-rich
ones of l08_nascent_hdl had no later use. Free outside LCAT binds
either particle reversibly. The bound enzyme then esterifies one
cholesterol with the particle's phosphatidylcholine and leaves.
Free LCAT is the partner that limits the step, and both particle
kinds compete for it. Nascent particles are also wanted by ABCG1
and ABCG4 enrichment, so LCAT and enrichment draw the same pool.

The next use of the product is where this connects. The matured
particle joins offered HDL of l08_ildr1, which SR-BI, PLTP, CETP,
ABCG1 and ABCG4 already use. Its ester joins HDL cholesteryl oleate
of l10_cetp, the pool that CETP and SR-BI selective uptake draw.
The lysophosphatidylcholine joins outside LPC palmitate, the
MFSD2A substrate of l12_mfsd2a. A cholesterol-rich particle keeps
its second cholesterol, which joins the HDL free cholesterol
tracer of l06_abcg4.

R-HSA-266315. LCAT also binds spherical HDL. The same free enzyme
docks on an offered HDL particle and, while bound, esterifies HDL
free cholesterol, the tracer that ABCG1, ABCG4 and SR-BI load, into
HDL cholesteryl oleate. SR-BI returns free cholesterol from HDL to
the cell surface but not ester in l11_scarb1, so esterification
lowers that return and raises what CETP and SR-BI selective uptake
can take. Docking spends one offered particle, as CETP docking
does, so LCAT also competes with SR-BI, PLTP and CETP for HDL.
Free LCAT limits the step when HDL is plentiful. HDL
phosphatidylcholine is not a tracked amount on spherical HDL, so
its use and the lysophosphatidylcholine it would yield are both
left out there. They are unknown, not zero.

One esterification per particle unit stands for the many that
build a core, and fusion of discs is not resolved. The acyl donor
is read as 1-palmitoyl-2-oleoyl phosphatidylcholine to match the
existing oleate ester and palmitate LPC labels. LCAT is an
optional secreted cohort, zero by default. Zero is a default, not
a measurement. All particles here carry apoA-I, so activation is
not a separate state.

Compare offered HDL, HDL ester, SR-BI ester uptake and SR-BI
free cholesterol return at equal ABCA1 lipidation across LCAT
supply. Count LCAT in free and the three bound forms, and HDL
particles in offered and LCAT-bound. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l04_apoa1_ppara import loaded as nascent
from runs.contributions.l06_abcg4 import cargo as hdl_free_cholesterol
from runs.contributions.l08_ildr1 import hdl
from runs.contributions.l08_nascent_hdl import rich
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cetp import ester as hdl_ester
from runs.contributions.l12_mfsd2a import outer as outside_lpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NascentMaturation(Component):
    source = (
        "PMID 9829992 for reversible binding, Kd 2.3e-7 M, not "
        "mapped to U. Borrow the 1/(U T) HDL docking scale and a "
        "0.5/T release. Assume 1/T esterification per bound enzyme. "
        "One phosphatidylcholine and one cholesterol in, one "
        "cholesteryl ester and one lysophosphatidylcholine out. The "
        "enzyme is released unchanged with the matured particle."
    )
    enzyme: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    matured: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    catalytic = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * enzyme * particle,
                 per_cycle=[spend(1, enzyme), spend(1, particle), form(1, held)])
    unbind = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, enzyme), form(1, particle)])
    esterify = cycle(rate=catalytic * held,
                     per_cycle=[spend(1, held), form(1, enzyme), form(1, matured),
                                form(1, ester), form(1, lyso)],
                     publish_extent=True)


class RichMaturation(Component):
    source = (
        "Same binding and chemistry as NascentMaturation. The "
        "particle carries two cholesterol and one "
        "phosphatidylcholine, so one cholesterol is esterified and "
        "the other stays on the matured particle as free cholesterol."
    )
    enzyme: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    matured: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    spare: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    catalytic = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * enzyme * particle,
                 per_cycle=[spend(1, enzyme), spend(1, particle), form(1, held)])
    unbind = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, enzyme), form(1, particle)])
    esterify = cycle(rate=catalytic * held,
                     per_cycle=[spend(1, held), form(1, enzyme), form(1, matured),
                                form(1, ester), form(1, lyso), form(1, spare)],
                     publish_extent=True)


class SphericalEsterification(Component):
    source = (
        "PMID 9829992 for reversible binding to HDL. Borrow the "
        "1/(U T) docking and 1/T residence that l10_cetp uses for a "
        "protein on a spherical particle. Assume 1/T esterification "
        "per bound enzyme at saturating HDL free cholesterol with a "
        "1 U midpoint. One cholesterol gives one cholesteryl ester. "
        "The acyl donor is untracked HDL phosphatidylcholine. The "
        "enzyme is retained and leaves with the particle intact."
    )
    enzyme: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    catalytic = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(rate=association * enzyme * particle,
                 per_cycle=[move(1, enzyme, held), spend(1, particle)])
    unbind = cycle(rate=release * held,
                   per_cycle=[move(1, held, enzyme), form(1, particle)])
    esterify = flow(source=sterol, target=ester,
                    rate=catalytic * held * sterol / (half + sterol), publish_total=True)


enzyme = cell.stock(cytosol, "outside_free_lcat", U)
on_sphere = cell.stock(cytosol, "lcat_spherical_hdl", U)
on_nascent = cell.stock(cytosol, "lcat_nascent_hdl", U)
on_rich = cell.stock(cytosol, "lcat_cholesterol_rich_nascent_hdl", U)
parts: tuple[Component, ...] = (
    NascentMaturation(enzyme=enzyme, particle=nascent, held=on_nascent, matured=hdl,
                      ester=hdl_ester, lyso=outside_lpc).named("l08_lcat_nascent_hdl"),
    RichMaturation(enzyme=enzyme, particle=rich, held=on_rich, matured=hdl, ester=hdl_ester,
                   lyso=outside_lpc, spare=hdl_free_cholesterol).named("l08_lcat_rich_nascent_hdl"),
    SphericalEsterification(enzyme=enzyme, particle=hdl, held=on_sphere,
                            sterol=hdl_free_cholesterol,
                            ester=hdl_ester).named("l08_lcat_spherical_hdl"),
    Access(pool=enzyme).named("l08_free_lcat_access"),
    synthesis(enzyme, 0 * U / T, source="Optional secreted LCAT arrival. Zero is a default."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T clearance of free LCAT. Bound enzyme protected."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, on_nascent: 0 * U, on_rich: 0 * U, on_sphere: 0 * U}
