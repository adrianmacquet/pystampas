https://wiki.ligo.org/CBC/Searches/O4Information#A_39Chunks_39_47_Analysis_boundaries

#  chunk       start         end    livetime

     0  1366675218  1368933107     2257889   Fri Apr 28 00:00:00 UTC 2023

     1  1368975618  1370097052     1016508   Wed May 24 15:00:00 UTC 2023
     2  1370097052  1371306087     1053810   Tue Jun 06 14:30:34 UTC 2023
     3  1371306087  1372546081     1084877   Tue Jun 20 14:21:09 UTC 2023
     4  1372546081  1373711624      999904   Tue Jul 04 22:47:43 UTC 2023
     5  1373711624  1374936316      969644   Tue Jul 18 10:33:26 UTC 2023
     6  1374936316  1376144770      965380   Tue Aug 01 14:44:58 UTC 2023
     7  1376144770  1377355516     1097777   Tue Aug 15 14:25:52 UTC 2023
     8  1377355516  1378565116     1087781   Tue Aug 29 14:44:58 UTC 2023
     9  1378565116  1379774716     1086368   Tue Sep 12 14:44:58 UTC 2023
    10  1379774716  1380984316     1071156   Tue Sep 26 14:44:58 UTC 2023
    11  1380984316  1382195103     1058305   Tue Oct 10 14:44:58 UTC 2023
    12  1382195103  1383404656      978091   Tue Oct 24 15:04:45 UTC 2023
    13  1383404656  1384588801     1014410   Tue Nov 07 15:03:58 UTC 2023
    14  1384588801  1385822808      810377   Tue Nov 21 07:59:43 UTC 2023
    15  1385822808  1387206946     1110970   Tue Dec 05 14:46:30 UTC 2023
    16  1387206946  1388233982      874308   Thu Dec 21 15:15:28 UTC 2023
    17  1388233982  1389463218     1229236   Tue Jan 02 12:32:44 UTC 2024

python scripts/get_definer.py O4 params/run.yml
python scripts/populate_vetos.py vetos/burst/O4/H1L1-HOFT_C00_O4_CWBLONGDURATION.xml
python scripts/populate_vetos.py vetos/burst/O4/H1L1-HOFT_C00_O4_BURST.xml
python scripts/generate_segments.py  O4 1368975618 1389463218 params/run.yml --ifos H1 L1 --calibration C00 C00 --minDur 500 --output out.txt

Then copy the output file in runs/O4/

All-sky chunks correspond to 4 CBC chunks
chunk1  1-4
chunk2  5-8
chunk3  9-12
chunk4 13-17

Parameter files:

bkg.yml
burstegard.yml
inj.yml
seedless.yml

waveforms.yml

segments-H1L1-C00-04-02-2024.txt
frequencies_notched-H1L1-C00.txt

