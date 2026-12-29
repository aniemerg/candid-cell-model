"""Two routes limit myocardin coactivation at the resident ACTA2 SRF.

P11831 PMID 15014501 supports ELK1 and myocardin competition at
SRF in smooth muscle. Select ERK-responsive ELK1 using S383P as a
proxy. Assume a permissive ACTA2 footprint, silent with ELK1 even
though the FOS footprint with the same factor is productive.
PMID 16054032 supports FOXO4 inhibition through myocardin binding.
Represent this as reversible pre-capture of free myocardin, assuming
the JNK-marked nuclear FOXO4 cohort retains binding competence.
No direct FOXO4-SRF interaction or promoter displacement inferred.

At matched promoter weight vary nuclear FOXO4 and ELK1 separately.
Less available myocardin leaves SRF available for MKL1. Bound ELK1
also excludes MKL1. Compare ACTA2 message and cofilin capture, FOS
RNA and CAT output. One masked pair reserves one FOXO4 with two
phosphates and one MYOCD. Each new ACTA2 state holds a single
phospho-ELK1 and one existing SRF footprint.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l07_elk1 import marked
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_mkl1 import SrfContact, site
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rala_foxo4 import nuclear
from runs.contributions.l12_myocd import free
from runs.nuclear_inventory import cell, nucleus


class SrfExclusion(SrfContact):
    source = "PMID 15014501. Assume same 1/(U T) accessible recruitment and 2 T dwell as myocardin."


class MyocardinMask(BAF45Binding):
    source = "PMID 16054032. Match SRF contact rates to isolate finite partner effects."


silent = cell.stock(nucleus, "acta2_srf_elk1_ps383", U)
masked = cell.stock(nucleus, "foxo4_myocd", U)
parts: tuple[Component, ...] = (
    SrfExclusion(free=marked, vacant=site, bound=silent, opened=ac.opened, closed=ac.closed),
    MyocardinMask(scaffold=free, partner=nuclear, assembled=masked),
    RemodelerAccess(pool=free).named("free_myocd_access"),
)
start: dict[Stock, Quantity] = {silent: 0 * U, masked: 0 * U}
