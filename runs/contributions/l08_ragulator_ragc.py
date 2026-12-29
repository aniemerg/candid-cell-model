"""R-HSA-9639286. Ragulator ejects GTP from RagC without hydrolysis.

PMID 30181260 (Shen and Sabatini 2018, purified proteins): Ragulator
triggers GTP release from RagC and so resolves the locked inactive
state of the Rag heterodimer. SLC38A9 acts on RagA separately, in
l10_slc38a9_raga. The
GDP-bound RagC is the form that recruits mTORC1. Reactome extends
the step to RagD by inference only.

l11_rragc moves RagC-GTP to RagC-GDP only through FLCN-FNIP
hydrolysis. Add the second, non-hydrolytic route. The source is
RagC-GTP and the destination RagC-GDP, the same two states the
GAP connects. The RaptorAccess gate in l11_rragc reads the GDP
state, so mTORC1 recruitment rises with Ragulator even when FLCN
is scarce. The catalyst is the intact Ragulator pentamer of
l11_arl5b, assembled in l08_lamtor3. It is retained, so the same
pentamers keep serving ARL5B exchange.

Free nucleotides stay buffered for this cohort, as its owner set
them. In the cell one GTP is released and one GDP bound per event
and no phosphate is produced. The V-ATPase members of the Reactome
catalyst set are not required by the cited experiment and are not
read here. RagD is left to l09_rragd.

This changes the default RagC balance, because Ragulator starts
at 1 U. Compare RagC-GDP and lysosomal mTORC1 across Ragulator
amounts at fixed FLCN-FNIP. Implemented, not exercised.
"""
from cellmodel import Component, Stock, Quantity, T, U, flow, parameter, reads_amount
from runs.contributions.l11_arl5b import gef as ragulator
from runs.contributions.l11_rragc import gdp as ragc_gdp, gtp as ragc_gtp


class GtpEjection(Component):
    source = (
        "PMID 30181260. Direction measured with purified proteins. "
        "No rate is transferred. Assume 0.4/(U T), so 1 U Ragulator "
        "matches the 0.4/T spontaneous reload assumed in l11_rragc. "
        "Assume the ARL5-accessible Ragulator pool is the one that "
        "tethers these Rag heterodimers, with no dependence on the "
        "RagA/B arm. Nucleotide-free RagC is not resolved."
    )
    catalyst: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    permissive: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * T), nonnegative=True)
    eject = flow(source=loaded, target=permissive, rate=activity * catalyst * loaded,
                 publish_total=True)


parts: tuple[Component, ...] = (
    GtpEjection(catalyst=ragulator, loaded=ragc_gtp,
                permissive=ragc_gdp).named("l08_ragulator_ragc_gtp_ejection"),
)
start: dict[Stock, Quantity] = {}
