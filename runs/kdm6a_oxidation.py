"""Return one methyl level at a time with free nuclear KDM6A.

Use in the SAM-limited PRC2 scenario. Hong et al., PNAS 2007, Fig. 1,
PMC2141795, show activity against all three states on core histones, with
less activity on the mono state. Assume distributive oxidation. H3K27
sites compete for one enzyme capacity. The relative weight, maximum
turnover (borrow the 0.3/T scale in methylation.KDM6A), accessible-site
midpoint and 2-oxoglutarate midpoint are illustrative.

Chakraborty et al., Science 2019, Fig. 1E, PMC7336390, report an apparent
oxygen Km of 180 ± 40 µM for a purified KDM6A catalytic fragment. Transfer
the central value to full-length free enzyme with the 100 µM/U oxygen
mapping used by l10_hgd. Assume rapid solute exchange and buffered iron.
Each oxidation returns the site one state lower, including the last step
from monomethylated to unmodified. Use the existing nuclear formaldehyde
account from l04_mll3_partners. Counts here refer to free enzyme only.
The MLL3 and MLL4 cohorts still occupy KDM6A and have their own activity.
"""

from cellmodel import Component, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l04_mll3_partners import released
from runs.contributions.l07_aebp2 import me1, me2
from runs.contributions.l10_maoa import oxygen
from runs.methylation import kdm6a
from runs.nuclear_inventory import marked, unmarked


class FreeUTX(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    o2: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    activity = parameter(0.3 / T, nonnegative=True)
    site_half = parameter(0.25 * U, within=(0.001, 1000))
    oxygen_half = parameter(1.8 * U, within=(0.001, 1000))
    keto_half = parameter(0.5 * U, within=(0.001, 1000))
    mono_weight = parameter(0.1, within=(0, 1))
    _common = (
        activity * active / (site_half + tri + di + mono)
        * o2 / (oxygen_half + o2) * keto / (keto_half + keto)
    )
    tri_to_di = cycle(
        rate=_common * tri,
        per_cycle=[move(1, tri, di), move(1, keto, succinate),
                   spend(1, o2), form(1, co2), form(1, aldehyde)],
        publish_extent=True,
    )
    di_to_mono = cycle(
        rate=_common * di,
        per_cycle=[move(1, di, mono), move(1, keto, succinate),
                   spend(1, o2), form(1, co2), form(1, aldehyde)],
        publish_extent=True,
    )
    mono_to_bare = cycle(
        rate=_common * mono_weight * mono,
        per_cycle=[move(1, mono, bare), move(1, keto, succinate),
                   spend(1, o2), form(1, co2), form(1, aldehyde)],
        publish_extent=True,
    )


oxidation = FreeUTX(
    active=kdm6a, tri=marked, di=me2, mono=me1, bare=unmarked,
    o2=oxygen, keto=carbon.keto, succinate=carbon.succinate,
    co2=carbon.gas, aldehyde=released,
).named("free_kdm6a")
