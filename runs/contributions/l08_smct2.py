"""Human SLC5A12 Q1EHB4 RHEA:75791, low affinity proximal
tubule uptake (PMID 17692818). At equal filtered lactate, compare
MCT1 efflux and pump demand with and without an apical SMCT2 pulse.
Count one Na per lactate in either direction. Keep filtrate separate
from both the basolateral bath and the downstream TAL lumen.

All three substrates, and one site for them (R-HSA-8876312, Reactome
human release 99, "SLC5A12 cotransports Na+ with LACT, PYR, NCA from
extracellular region to cytosol"). The same reference this module was
built on reports the full substrate range: human SMCT2 expressed in
mammalian cells or Xenopus oocytes "mediates Na(+)-coupled transport of
lactate, pyruvate and nicotinate", with affinities for all three lower
than human SMCT1's, and several NSAIDs inhibit its nicotinate transport
as they do SMCT1's. Only lactate was carried here. The two others are
added on the same carrier and, because this component already divides
by an occupancy denominator rather than assuming a linear regime, they
compete with lactate for the site: loading any one lowers the other
two. That is the difference from l08b_smct1_cargoes, which states that
it represents no such competition for SMCT1.

Which source and destination move oppositely, and what uses the cargo.
Each transfer takes one substrate and one sodium from the proximal
filtrate and puts both in the cytosol, so filtrate sodium -- the pool
OCTN2 also draws on in l08_octn2 -- falls together with whichever
substrate is moving, while cytosolic sodium rises and adds to the
Na/K pump's ATP bill in l10_nak. Downstream of the cargo: lactate
enters the cytosolic pool LDH oxidises (l06_ldh4), pyruvate the pool
that feeds PDH (l10_pyruvate), which is also what SMCT1 delivers in
l11_smct1 on a different transporter, and nicotinate the Preiss-Handler
pool of l10_naprt, which with PRPP and ATP becomes nicotinic acid
mononucleotide, then deamido-NAD in l10_nmnat1 and NAD+ in
l06_nadsyn1. So one filtrate pulse on this carrier reaches glycolytic
redox, mitochondrial oxidation and the NAD+ pool by three different
routes, and the three compete at the point of entry.

Measured and assumed for the addition. Measured: that all three are
substrates, and that their affinities are lower than SMCT1's --
PMID 17692818 gives no constant for any of them. Assumed: the same
weak 10 U binding already chosen here for lactate is used for pyruvate
and nicotinate, so the three are equally weighted; the only evidence
constraining them is the comparison with SMCT1, which bounds them from
one side and does not separate them from each other. Assumed too: one
sodium per substrate for all three, following the 1:1 coupling this
module already chose for lactate, with no voltage factor. The NSAID
inhibition is recorded and not modelled: no NSAID pool exists in this
cell, and inventing one would be a disconnected addition.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import lactate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in
from runs.contributions.l10_naprt import nicotinate
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SodiumLactate(Component):
    source = (
        "Assume equal volumes, random independent binding on each face "
        "and symmetric turnover at 1/T. Choose weak lactate binding "
        "(10 U) relative to a unit pulse and sodium midpoint 3 U at "
        "the shared initial cytosolic amount. No voltage factor for 1:1. "
        "PMID 17692818 adds pyruvate and nicotinate as substrates of the "
        "same carrier with affinities below SMCT1's but no constant for "
        "any of them, so each is given the same weak 10 U binding and "
        "enters the one occupancy denominator: the three compete for the "
        "site, and each term reduces to the lactate-only expression when "
        "the other two pools are empty."
    )
    active: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    lac_o: Stock = reads_amount(U)
    lac_i: Stock = reads_amount(U)
    pyr_o: Stock = reads_amount(U)
    pyr_i: Stock = reads_amount(U)
    nca_o: Stock = reads_amount(U)
    nca_i: Stock = reads_amount(U)
    kn = parameter(3 * U, within=(0.001, 1000))
    kl = parameter(10 * U, within=(0.001, 1000))
    kp = parameter(10 * U, within=(0.001, 1000))
    kc = parameter(10 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    # Weight each substrate by the lactate affinity over its own, so one
    # denominator in lactate equivalents serves all three.
    _wp = kl / kp
    _wc = kl / kc
    _outside = lac_o + _wp * pyr_o + _wc * nca_o
    _inside = lac_i + _wp * pyr_i + _wc * nca_i
    _capacity = turnover * active / (
        (kn + na_o) * (kl + _outside) + (kn + na_i) * (kl + _inside)
    )
    uptake = cycle(rate=_capacity * na_o * lac_o,
                   per_cycle=[move(1, na_o, na_i), move(1, lac_o, lac_i)], publish_extent=True)
    release = cycle(rate=_capacity * na_i * lac_i,
                    per_cycle=[move(1, na_i, na_o), move(1, lac_i, lac_o)], publish_extent=True)
    uptake_pyruvate = cycle(rate=_capacity * na_o * _wp * pyr_o,
                            per_cycle=[move(1, na_o, na_i), move(1, pyr_o, pyr_i)],
                            publish_extent=True)
    release_pyruvate = cycle(rate=_capacity * na_i * _wp * pyr_i,
                             per_cycle=[move(1, na_i, na_o), move(1, pyr_i, pyr_o)],
                             publish_extent=True)
    uptake_nicotinate = cycle(rate=_capacity * na_o * _wc * nca_o,
                              per_cycle=[move(1, na_o, na_i), move(1, nca_o, nca_i)],
                              publish_extent=True)
    release_nicotinate = cycle(rate=_capacity * na_i * _wc * nca_i,
                               per_cycle=[move(1, na_i, na_o), move(1, nca_i, nca_o)],
                               publish_extent=True)


active = cell.stock(cytosol, "apical_slc5a12", U)
na = cell.stock(cytosol, "proximal_filtrate_sodium", U)
filtered = cell.stock(cytosol, "proximal_filtrate_lactate", U)
# The two new filtrate pools are declared here with the lactate one.
# Both cytosolic partners exist already: pyruvate in l10_pyruvate and
# nicotinate in l10_naprt, whose policy stays with l08_oat10.
filtered_pyruvate = cell.stock(cytosol, "proximal_filtrate_pyruvate", U)
filtered_nicotinate = cell.stock(cytosol, "proximal_filtrate_nicotinate", U)
route = SodiumLactate(active=active, na_o=na, na_i=sodium_in, lac_o=filtered, lac_i=lactate,
                      pyr_o=filtered_pyruvate, pyr_i=pyruvate,
                      nca_o=filtered_nicotinate, nca_i=nicotinate)
parts: tuple[Component, ...] = (
    route,
    Access(pool=filtered).named("proximal_filtrate_lactate_access"),
    Access(pool=filtered_pyruvate).named("proximal_filtrate_pyruvate_access"),
    Access(pool=filtered_nicotinate).named("proximal_filtrate_nicotinate_access"),
    synthesis(active, 0 * U / T, source="Optional proximal tubule delivery only."),
    degradation(active, 0.05 / T, source="Borrow 20 T SMCT1 surface lifetime."),
)
# Each filtrate pool starts empty: no vitamin or substrate pulse in the
# reference scenario, not an unknown amount.
start: dict[Stock, Quantity] = {
    active: 0 * U, na: 0 * U, filtered: 0 * U,
    filtered_pyruvate: 0 * U, filtered_nicotinate: 0 * U,
}
