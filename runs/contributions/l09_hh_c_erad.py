"""DHH and IHH C-terminal fragments reach the HRD1 client pool through ER lectins.

Reactome R-HSA-5362412 (release 99, Reaction, ER membrane): SYVN1
(HRD1), in the SEL1:SYVN1:DERL2:VCP retrotranslocon with OS9 or
ERLEC1, ubiquitinates Hh C-terminal fragments. Its preceding events
R-HSA-5362437 and R-HSA-5362441 bind the fragment to a lectin and
bring it to SEL1. PMID 21357747 (cultured cells, HEK293 for the
ubiquitination assay): the fragment left by Hh self-cleavage is a
constitutive luminal ERAD substrate that needs Hrd1, Sel1, p97 and the
proteasome. No rate constant is reported.

The cell already holds the ubiquitination itself: HRD1 commitment in
l09_erad lumps tagging with extraction, and the SHH fragment of
l11_shh enters its client pool directly. The DHH and IHH fragments of
l02_dhh and l11_ihh had no exit. Give them the lectin step of the
event's complex, using the OS9 and XTP3B (ERLEC1) sites of l02_os9
that trimmed glycoproteins also use, and deliver them to the same
presented pool. From there the existing HRD1, extraction and
proteasome steps act and are shared with every other ERAD client.

Released partners: each delivery returns its lectin site. HRD1 is a
retained catalyst in l09_erad. Niu et al. hepatocyte totals (PMID
35579278), 4.54e5 OS9 and 1.32e5 ERLEC1 copies per cell, are not
mapped onto the equal 0.5 U site pools. The ERLEC1 hepatocyte
half-lives of 98 and 91 h (PMID 29449567) are not used, since the
sites are held stable over a pulse.

Compare, at equal HRD1, clearance of trimmed glycoprotein clients and
proteasome occupancy with and without a DHH or IHH pulse. Implemented
without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dhh import detached as dhh_c
from runs.contributions.l02_os9 import os9, xtp3b
from runs.contributions.l09_erad import presented
from runs.contributions.l11_ihh import detached as ihh_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FragmentLectinRoute(Component):
    source = (
        "R-HSA-5362437, R-HSA-5362441 and R-HSA-5362412, PMID "
        "21357747. Borrow the l02_os9 lectin values: capture at "
        "1/(U T) per free site, equal for both lectins, and a 1 T "
        "delivery delay to the HRD1 client pool with the site "
        "returned. Capture is treated as committed. Assumed and "
        "replaceable. Both lectin branches sit in one component, "
        "so the fragment needs no separate sharing policy."
    )
    fragment: Stock = reads_amount(U)
    os9: Stock = reads_amount(U)
    xtp3b: Stock = reads_amount(U)
    on_os9: Stock = reads_amount(U)
    on_xtp3b: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    capture_os9 = cycle(rate=association * fragment * os9,
                        per_cycle=[move(1, fragment, on_os9), spend(1, os9)])
    capture_xtp3b = cycle(rate=association * fragment * xtp3b,
                          per_cycle=[move(1, fragment, on_xtp3b), spend(1, xtp3b)])
    deliver_os9 = cycle(rate=delivery * on_os9,
                        per_cycle=[move(1, on_os9, target), form(1, os9)], publish_extent=True)
    deliver_xtp3b = cycle(rate=delivery * on_xtp3b,
                          per_cycle=[move(1, on_xtp3b, target), form(1, xtp3b)],
                          publish_extent=True)


steps: list[Component] = []
start: dict[Stock, Quantity] = {}
for key, fragment in (("dhh", dhh_c), ("ihh", ihh_c)):
    on_os9, on_xtp3b = held = tuple(cell.stock(cytosol, prefix + key + "_c", U)
                                    for prefix in ("er_os9_", "er_xtp3b_"))
    start.update(dict.fromkeys(held, 0 * U))
    steps.append(FragmentLectinRoute(fragment=fragment, os9=os9, xtp3b=xtp3b, on_os9=on_os9,
                                     on_xtp3b=on_xtp3b, target=presented).named("l09b_" + key + "_c_lectins"))
# Each held stock counts one fragment and one lectin site. As in l09_erad,
# cytosol indexes the ER boundary. Lectin sites keep the policies
# published in l10_edem3.
parts: tuple[Component, ...] = tuple(steps)
