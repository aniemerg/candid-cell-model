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
    'ACOX1': (False, 'Q15067', 'mid_rate', 5575, (53.573, 56.111)),
    'ACOX2': (False, 'Q99424', 'mid_time', 6688, (349.502, 464.677)),
    'ACY1': (False, 'Q03154', 'mid_rate', 5579, (206.442, 217.713)),
    'ADNP': (False, 'Q9H2P0', 'one', 1230, (0.042270311,)),
    'AGL': (False, 'P35573', 'mid_rate', 129, (319.734, 339.121)),
    'AGPAT3': (False, 'Q9NRZ7', 'mid_rate', 135, (108.306, 99.359)),
    'ALDH3A2': (False, 'P51648', 'mid_time', 183, (124.447, 119.666)),
    'ALDOC': (False, 'P09972', 'one', 348, (1.56798e-05,)),
    'ALG5': (False, 'Q9Y673', 'mid_time', 196, (153.166, 232.221)),
    'ARHGAP1': (False, 'Q07960', 'one', 711, (0.002923526,)),
    'ARHGAP18': (False, 'Q8N392', 'one', 1008, (0.007997347,)),
    'ARIH1': (False, 'Q9Y4X5', 'one', 1452, (0.002477335,)),
    'ASF1A': (False, 'Q9Y294', 'one', 1426, (0.038717904,)),
    'ATAD2': (False, 'Q6PL18', 'one', 927, (0.121575436,)),
    'ATP13A3': (False, 'Q9H7F0', 'mid_rate', 6755, (22.508, 24.1)),
    'ATP6V0A1': (False, 'Q93050', 'mid_rate', 434, (48.0, 49.603)),
    'BUB3': (False, 'O43684', 'mid_rate', 566, (54.322, 58.032)),
    'CERS2': (False, 'Q96G23', 'mid_time', 5689, (54.196, 55.985)),
    'CHD2': (False, 'O14647', 'mid_rate', 848, (27.311, 25.574)),
    'CHD8': (False, 'Q9HCK8', 'one', 1272, (0.083303141,)),
    'CTSZ': (False, 'Q9UBR2', 'mid_rate', 1080, (63.309, 63.657)),
    'CYB5R3': (False, 'P00387', 'mid_time', 1109, (94.465, 95.45)),
    'DDX27': (False, 'Q96GQ7', 'mid_time', 1176, (30.65, 29.682)),
    'DECR2': (False, 'Q9NUI1', 'mid_rate', 6591, (154.744, 147.164)),
    'DHCR7': (False, 'Q9UBM7', 'mid_rate', 1222, (65.666, 79.432)),
    'DNAJA1': (False, 'P31689', 'mid_time', 1265, (46.551, 47.102)),
    'DNAJB4': (False, 'Q9UDY4', 'one', 1353, (0.018716241,)),
    'DUT': (False, 'P33316', 'one', 469, (0.01412669,)),
    'EBP': (False, 'Q15125', 'mid_rate', 1360, (119.443, 120.24)),
    'EDEM3': (False, 'Q9BZQ6', 'mid_time', 5789, (43.624, 43.19)),
    'EEFSEC': (False, 'P57772', 'mid_rate', 1380, (98.946, 112.094)),
    'ELAC2': (False, 'Q9BQ52', 'mid_time', 1436, (24.517, 23.693)),
    'ELOVL5': (False, 'Q9NYP7', 'mid_time', 5795, (37.082, 36.565)),
    'ENTPD5': (False, 'O75356', 'mid_time', 5801, (79.807, 81.691)),
    'ERP44': (False, 'Q9BS26', 'mid_rate', 1511, (128.925, 124.111)),
    'EXT1': (False, 'Q16394', 'one', 848, (0.161167546,)),
    'FASTKD2': (False, 'Q9NYY8', 'mid_time', 1610, (21.275, 20.495)),
    'FDX1': (False, 'P10109', 'mid_rate', 1636, (69.35, 63.948)),
    'FKBP14': (False, 'Q9NWM8', 'one', 1317, (0.051904422,)),
    'FKBP2': (False, 'P26885', 'mid_rate', 1659, (192.934, 185.422)),
    'G6PD': (False, 'P11413', 'one', 356, (1.90392e-05,)),
    'GATAD2A': (False, 'Q86YP4', 'mid_rate', 1739, (17.371, 17.651)),
    'GBE1': (False, 'Q04446', 'mid_rate', 1743, (148.189, 188.871)),
    'GNS': (False, 'P15586', 'mid_time', 1844, (41.768, 41.269)),
    'GTPBP4': (False, 'Q9BZE4', 'mid_rate', 1924, (41.491, 42.705)),
    'GUSB': (False, 'P08236', 'mid_rate', 1927, (390.317, 486.361)),
    'H6PD': (False, 'O95479', 'mid_time', 1937, (111.091, 195.023)),
    'HABP4': (False, 'Q5JVS0', 'one', 881, (0.022290327,)),
    'HAL': (False, 'P42357', 'mid_time', 6450, (166.673, 170.201)),
    'HEATR3': (False, 'Q7Z4Q2', 'one', 952, (0.035235235,)),
    'HIP1R': (False, 'O75146', 'mid_time', 2005, (41.536, 40.353)),
    'HSD17B2': (False, 'P37059', 'mid_rate', 7066, (99.101, 107.912)),
    'HSD17B4': (False, 'P51659', 'mid_rate', 2081, (150.334, 153.516)),
    'IPO8': (False, 'O15397', 'one', 166, (0.035499257,)),
    'ITGA1': (False, 'P56199', 'mid_rate', 7086, (87.306, 84.632)),
    'ITGA11': (False, 'Q9UKX5', 'one', 1389, (0.107296341,)),
    'KIF2C': (False, 'Q99661', 'one', 1157, (0.078860515,)),
    'LDHB': (False, 'P07195', 'one', 325, (4.62907e-05,)),
    'LIPA': (False, 'P38571', 'mid_rate', 5947, (28.109, 28.54)),
    'LSS': (False, 'P48449', 'mid_time', 2479, (76.028, 84.295)),
    'MAN1A1': (False, 'P33908', 'mid_time', 5965, (36.882, 36.457)),
    'MAN2B1': (False, 'O00754', 'mid_time', 2520, (48.811, 44.78)),
    'MAT2A': (False, 'P31153', 'one', 461, (0.01537027,)),
    'MDH1': (False, 'P40925', 'mid_time', 2599, (227.446, 224.645)),
    'MFN1': (False, 'Q8IWA4', 'mid_rate', 2643, (30.551, 27.054)),
    'MINPP1': (False, 'Q9UNW1', 'mid_rate', 7171, (42.525, 37.299)),
    'MPDU1': (False, 'O75352', 'mid_time', 2709, (179.058, 176.019)),
    'MSRA': (False, 'Q9UJ68', 'mid_time', 2805, (207.345, 209.66)),
    'MTPN': (False, 'P58546', 'one', 602, (0.000595169,)),
    'NAA15': (False, 'Q9BXJ9', 'one', 1194, (0.001410832,)),
    'NAAA': (False, 'Q02083', 'mid_time', 2885, (205.285, 130.854)),
    'NAGLU': (False, 'P54802', 'mid_rate', 2895, (94.495, 102.301)),
    'NDUFA7': (False, 'O95182', 'mid_time', 2946, (112.363, 105.862)),
    'NDUFA8': (False, 'P51970', 'mid_time', 2947, (322.913, 346.592)),
    'NDUFS4': (False, 'O43181', 'mid_rate', 2968, (103.044, 83.932)),
    'NOL9': (False, 'Q5SY16', 'one', 885, (0.023095742,)),
    'NSDHL': (False, 'Q15738', 'mid_rate', 3101, (47.51, 46.761)),
    'PCCB': (False, 'P05166', 'mid_time', 3281, (223.217, 243.651)),
    'PCMT1': (False, 'P22061', 'mid_rate', 3287, (207.582, 247.278)),
    'PHGDH': (False, 'O43175', 'one', 171, (2.36319e-05,)),
    'PLXNA4': (False, 'Q9HCM2', 'one', 1273, (0.030099878,)),
    'POFUT1': (False, 'Q9H488', 'one', 1238, (0.015065378,)),
    'POLR2B': (False, 'P30876', 'mid_time', 3518, (51.815, 49.126)),
    'PSAT1': (False, 'Q9Y617', 'one', 1462, (0.002714699,)),
    'PTPN12': (False, 'Q05209', 'one', 700, (0.007162048,)),
    'PWP1': (False, 'Q13610', 'one', 757, (0.025296292,)),
    'RETSAT': (False, 'Q6NUM9', 'mid_time', 6133, (32.588, 32.335)),
}
