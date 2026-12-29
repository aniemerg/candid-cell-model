"""CPX-9061 human 2-oxoglutarate dehydrogenase complex. E3 through KGD4.

Complex Portal CPX-9061 (ECO:0005547, human table line 1557): OGDH
Q02218 x16 with thiamine diphosphate x16, DLST P36957 x24, DLD
P09622 x12 with FAD x12 and KGD4 P82909 (MRPS36) x6. R-HSA-9854473.
PMID 25210035 (yeast Kgd4, with the mammalian MRPS36 ortholog):
the adaptor recruits E3 to the E1-E2 core, and without it the core
forms, E3 is not recruited and activity falls. PMID 36854377
(cross-linking mass spectrometry of mammalian heart mitochondria):
MRPS36 bridges the DLST core and DLD in the eukaryotic complex,
which has no peripheral subunit-binding domain on E2.

l10_dlst already runs the three-step chemistry on an OGDH-bound DLST
arm cohort with its own DLD. That DLD had a private supply and loss.
Here it comes from the one free DLD pool of l03_dld and stays only
while a KGD4 adaptor holds it. So the adaptor, or free DLD under
BCKDH, glycine cleavage and oxoadipate demand, can limit the E3
step. A shortage leaves DLST arms as dithiol. Then 2-oxoglutarate
capture, succinyl-CoA release and NADH formation in l10_dlst all
slow together.

Which subunit limits. Niu PMID 35579278 EV2 Tab3, hepatocyte
medians: OGDH 2.9e5 (row 5129) and DLD 2.34e6 (row 3334) copies per
cell. At 16 OGDH and 12 DLD per complex, every OGDH assembled would
hold about 2.2e5 DLD, a tenth of the total. E1 bounds the number of
complexes on that count. KGD4 has no estimate in the packet.
Unknown, not zero. Compartment and active fraction unresolved, so
no U scale is taken. E1 and arm supply stay in l10_dlst.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend, form
from runs.contributions.l03_dld import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dlst import e3
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdaptorDocking(Component):
    source = (
        "CPX-9061 has 6 KGD4 for 12 DLD, one per E3 dimer. DLD units "
        "here are not resolved into chains, so count one adaptor per "
        "docked unit. Assumed rates, borrowed from the BCKDH docking "
        "in l03_dld: 1 U/T at unit free DLD and unit vacant adaptor, "
        "mean 1 T docked. Docked DLD is read by l10_dlst as catalyst "
        "and is retained through turnover."
    )
    free: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=on * free * adaptor,
                 per_cycle=[move(1, free, docked), spend(1, adaptor)], publish_extent=True)
    undock = cycle(rate=off * docked,
                   per_cycle=[move(1, docked, free), form(1, adaptor)])


adaptor = cell.stock(matrix, "ogdh_vacant_kgd4", U)
# Mathieson PMID 29449567 Data 2 row 1259, non-dividing hepatocytes:
# DLST 181.889 and 184.102 h, mean 182.9955 h. Borrowed for the
# core-bound adaptor, for want of a KGD4 value, at the local 10 min/T.
loss = 0.693147 / (182.9955 * 6 * T)
parts: tuple[Component, ...] = (
    AdaptorDocking(free=free, adaptor=adaptor, docked=e3).named("l03b_kgd4_dld_docking"),
    # Assumed. Balances one U of vacant adaptor. Absorbs transcription,
    # translation, import and binding to the DLST core. No Translation
    # makes KGD4. Loss acts on vacant adaptors only.
    synthesis(adaptor, loss * (1 * U), source="Balance assumed unit vacant KGD4 on OGDH cores."),
    degradation(adaptor, loss, source="Borrow DLST half-life proxy, PMID 29449567 row 1259."),
    Access(pool=adaptor).named("l03b_kgd4_vacant_access"),
)
# With one U free DLD the unit docked cohort that l10_dlst starts
# with is at rest against one U of vacant adaptor. Total adaptor is
# vacant plus docked. Illustrative: lower adaptor supply and start,
# or raise BCKDH demand for DLD, and compare dithiol arms, NADH and
# succinyl-CoA at fixed 2-oxoglutarate.
start: dict[Stock, Quantity] = {adaptor: 1 * U}
