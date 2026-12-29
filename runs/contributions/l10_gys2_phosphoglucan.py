"""R-HSA-3780994. Hepatic GYS2 occasionally adds a phosphoglucose.

In the optional hepatic cohort of l10_hepatic compare phosphorylated
glycogen residues, laforin repair and its phosphate release as GYS2
extension runs. This supplies the hepatic phosphoglucan that the GYG2
laforin contact in l09_malin_laforin waits for. Each side event takes
one UDP-glucose from the pool shared with GYS1 and normal GYS2
extension, leaves one marked residue and releases UMP instead of UDP.
After laforin repair the two donor phosphates are in UMP and free
phosphate. GYS2 is retained. Without active GYS2 sets nothing happens.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, cycle, form, move, parameter, reads_amount, U
from runs.contributions.l01_laforin import marked
from runs.contributions.l02_dolichol import ump
from runs.contributions.l10_glycogen import udp_glucose
from runs.contributions.l10_hepatic import extension as hepatic, gys2


class HepaticGlucanSideReaction(Component):
    source = (
        "Reactome R-HSA-3780994 with P54840. Tagliabracci et al. 2011 "
        "(PMID 21356517): glycogen synthase transfers the beta "
        "phosphate of UDP-glucose into glycogen about once per 10000 "
        "glucose additions. Measured with the muscle enzyme. "
        "Borrowed: the same 1 in 9999 ratio as l10_glucan_phosphate, "
        "applied to the hepatic extension coefficient of l10_hepatic. "
        "Assumed: GYS2 makes the same error at the same frequency. "
        "C2 and C3 monoesters are pooled with those made by GYS1, so "
        "repair and tagging see one phosphoglucan pool. Sets are "
        "counted as in l10_hepatic."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ratio = parameter(1 / 9999, nonnegative=True)
    incorporate = cycle(rate=ratio * hepatic.activity * enzyme * donor,
                        per_cycle=[move(1, donor, product), form(1, released)], publish_extent=True)


parts: tuple[Component, ...] = (
    HepaticGlucanSideReaction(enzyme=gys2, donor=udp_glucose, product=marked,
                              released=ump).named("l10_gys2_phosphoglucose_side_reaction"),
)
start: dict[Stock, Quantity] = {}
