"""Selected human protein turnover calibrations for runs.protein_lifetimes.

Columns are default-use flag, UniProt accession, kinetic profile, source
row, and the source observations in the original units. A false flag makes
the transfer conditional on USE_REFERENCE. Existing protein and message
starts are independent of these whole-cell measurements.

mid_time and mid_rate use paired protein half-lives in hours from
nondividing primary human hepatocytes, PMID 29449567, Supplementary
Data 2. Transform the arithmetic mean half-life or average the two
individual rates, respectively. These are sensitivity choices.

one and young use fitted human RPE-1 rates in inverse hours, McShane et
al. (2016), PMID 27720452, Supplementary Table 4. one is the reported
exponential degradation rate. young has kA, kB and kAB in that order.
The early stage is fitted to abundance data, not assigned experimentally
to any particular cellular location or maturation process. Each input
to the model is a transfer across contexts and possibly molecular states.
"""

PROFILES = {
    'ADNP': (False, 'Q9H2P0', 'one', 1230, (0.042270311,)),
    'ALDOC': (False, 'P09972', 'one', 348, (1.56798e-05,)),
    'ARHGAP1': (False, 'Q07960', 'one', 711, (0.002923526,)),
    'ARHGAP18': (False, 'Q8N392', 'one', 1008, (0.007997347,)),
    'ARIH1': (False, 'Q9Y4X5', 'one', 1452, (0.002477335,)),
    'ASF1A': (False, 'Q9Y294', 'one', 1426, (0.038717904,)),
    'ATAD2': (False, 'Q6PL18', 'one', 927, (0.121575436,)),
    'CHD8': (False, 'Q9HCK8', 'one', 1272, (0.083303141,)),
    'DDX27': (False, 'Q96GQ7', 'mid_time', 1176, (30.65, 29.682)),
}
