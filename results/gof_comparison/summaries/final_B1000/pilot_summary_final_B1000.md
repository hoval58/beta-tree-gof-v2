# GOF comparison pilot summary

Run `final_B1000` used B = 1000 paired outer replicates.
KSD used 1000 centered-multinomial bootstrap replicates.
Projection-CvM and Energy used calibration bank `final_M9999`.

## Empirical size

| n | method | rejection_rate_alpha_05 | MCSE_alpha_05 | rejection_rate_alpha_10 | MCSE_alpha_10 |
| --- | --- | --- | --- | --- | --- |
| 250.0000 | Beta-tree | 0.0410 | 0.0063 | 0.0860 | 0.0089 |
| 250.0000 | Projection-CvM | 0.0560 | 0.0073 | 0.1030 | 0.0096 |
| 250.0000 | KSD | 0.0570 | 0.0073 | 0.1010 | 0.0095 |
| 250.0000 | Energy | 0.0540 | 0.0071 | 0.1010 | 0.0095 |
| 500.0000 | Beta-tree | 0.0370 | 0.0060 | 0.0710 | 0.0081 |
| 500.0000 | Projection-CvM | 0.0370 | 0.0060 | 0.0800 | 0.0086 |
| 500.0000 | KSD | 0.0460 | 0.0066 | 0.1020 | 0.0096 |
| 500.0000 | Energy | 0.0380 | 0.0060 | 0.0810 | 0.0086 |
| 1000.0000 | Beta-tree | 0.0430 | 0.0064 | 0.0850 | 0.0088 |
| 1000.0000 | Projection-CvM | 0.0490 | 0.0068 | 0.1080 | 0.0098 |
| 1000.0000 | KSD | 0.0500 | 0.0069 | 0.1090 | 0.0099 |
| 1000.0000 | Energy | 0.0490 | 0.0068 | 0.1100 | 0.0099 |

## Representative power at alpha = 0.05

| alternative | effect_label | n | method | rejection_rate | MCSE | number_failed |
| --- | --- | --- | --- | --- | --- | --- |
| correlation | 0.10 | 250.0000 | Beta-tree | 0.0720 | 0.0082 | 0.0000 |
| correlation | 0.10 | 250.0000 | Projection-CvM | 0.0590 | 0.0075 | 0.0000 |
| correlation | 0.10 | 250.0000 | KSD | 0.1060 | 0.0097 | 0.0000 |
| correlation | 0.10 | 250.0000 | Energy | 0.0590 | 0.0075 | 0.0000 |
| correlation | 0.10 | 500.0000 | Beta-tree | 0.1140 | 0.0101 | 0.0000 |
| correlation | 0.10 | 500.0000 | Projection-CvM | 0.0570 | 0.0073 | 0.0000 |
| correlation | 0.10 | 500.0000 | KSD | 0.1860 | 0.0123 | 0.0000 |
| correlation | 0.10 | 500.0000 | Energy | 0.0690 | 0.0080 | 0.0000 |
| correlation | 0.10 | 1000.0000 | Beta-tree | 0.1850 | 0.0123 | 0.0000 |
| correlation | 0.10 | 1000.0000 | Projection-CvM | 0.0680 | 0.0080 | 0.0000 |
| correlation | 0.10 | 1000.0000 | KSD | 0.3720 | 0.0153 | 0.0000 |
| correlation | 0.10 | 1000.0000 | Energy | 0.0870 | 0.0089 | 0.0000 |
| correlation | 0.20 | 250.0000 | Beta-tree | 0.2420 | 0.0135 | 0.0000 |
| correlation | 0.20 | 250.0000 | Projection-CvM | 0.0890 | 0.0090 | 0.0000 |
| correlation | 0.20 | 250.0000 | KSD | 0.3700 | 0.0153 | 0.0000 |
| correlation | 0.20 | 250.0000 | Energy | 0.1050 | 0.0097 | 0.0000 |
| correlation | 0.20 | 500.0000 | Beta-tree | 0.4510 | 0.0157 | 0.0000 |
| correlation | 0.20 | 500.0000 | Projection-CvM | 0.0960 | 0.0093 | 0.0000 |
| correlation | 0.20 | 500.0000 | KSD | 0.7640 | 0.0134 | 0.0000 |
| correlation | 0.20 | 500.0000 | Energy | 0.1670 | 0.0118 | 0.0000 |
| correlation | 0.20 | 1000.0000 | Beta-tree | 0.8400 | 0.0116 | 0.0000 |
| correlation | 0.20 | 1000.0000 | Projection-CvM | 0.2640 | 0.0139 | 0.0000 |
| correlation | 0.20 | 1000.0000 | KSD | 0.9870 | 0.0036 | 0.0000 |
| correlation | 0.20 | 1000.0000 | Energy | 0.5380 | 0.0158 | 0.0000 |
| correlation | 0.30 | 250.0000 | Beta-tree | 0.5600 | 0.0157 | 0.0000 |
| correlation | 0.30 | 250.0000 | Projection-CvM | 0.1530 | 0.0114 | 0.0000 |
| correlation | 0.30 | 250.0000 | KSD | 0.8370 | 0.0117 | 0.0000 |
| correlation | 0.30 | 250.0000 | Energy | 0.2420 | 0.0135 | 0.0000 |
| correlation | 0.30 | 500.0000 | Beta-tree | 0.9090 | 0.0091 | 0.0000 |
| correlation | 0.30 | 500.0000 | Projection-CvM | 0.3280 | 0.0148 | 0.0000 |
| correlation | 0.30 | 500.0000 | KSD | 0.9970 | 0.0017 | 0.0000 |
| correlation | 0.30 | 500.0000 | Energy | 0.6670 | 0.0149 | 0.0000 |
| correlation | 0.30 | 1000.0000 | Beta-tree | 1.0000 | 0.0000 | 0.0000 |
| correlation | 0.30 | 1000.0000 | Projection-CvM | 0.9190 | 0.0086 | 0.0000 |
| correlation | 0.30 | 1000.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| correlation | 0.30 | 1000.0000 | Energy | 0.9970 | 0.0017 | 0.0000 |
| correlation | 0.40 | 250.0000 | Beta-tree | 0.8610 | 0.0109 | 0.0000 |
| correlation | 0.40 | 250.0000 | Projection-CvM | 0.3070 | 0.0146 | 0.0000 |
| correlation | 0.40 | 250.0000 | KSD | 0.9960 | 0.0020 | 0.0000 |
| correlation | 0.40 | 250.0000 | Energy | 0.5900 | 0.0156 | 0.0000 |
| correlation | 0.40 | 500.0000 | Beta-tree | 0.9990 | 0.0010 | 0.0000 |
| correlation | 0.40 | 500.0000 | Projection-CvM | 0.8600 | 0.0110 | 0.0000 |
| correlation | 0.40 | 500.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| correlation | 0.40 | 500.0000 | Energy | 0.9890 | 0.0033 | 0.0000 |
| correlation | 0.40 | 1000.0000 | Beta-tree | 1.0000 | 0.0000 | 0.0000 |
| correlation | 0.40 | 1000.0000 | Projection-CvM | 1.0000 | 0.0000 | 0.0000 |
| correlation | 0.40 | 1000.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| correlation | 0.40 | 1000.0000 | Energy | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t3 | 250.0000 | Beta-tree | 0.9400 | 0.0075 | 0.0000 |
| heavy_tail | t3 | 250.0000 | Projection-CvM | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t3 | 250.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t3 | 250.0000 | Energy | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t3 | 500.0000 | Beta-tree | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t3 | 500.0000 | Projection-CvM | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t3 | 500.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t3 | 500.0000 | Energy | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t3 | 1000.0000 | Beta-tree | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t3 | 1000.0000 | Projection-CvM | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t3 | 1000.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t3 | 1000.0000 | Energy | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t5 | 250.0000 | Beta-tree | 0.1390 | 0.0109 | 0.0000 |
| heavy_tail | t5 | 250.0000 | Projection-CvM | 0.3520 | 0.0151 | 0.0000 |
| heavy_tail | t5 | 250.0000 | KSD | 0.8500 | 0.0113 | 0.0000 |
| heavy_tail | t5 | 250.0000 | Energy | 0.4220 | 0.0156 | 0.0000 |
| heavy_tail | t5 | 500.0000 | Beta-tree | 0.4040 | 0.0155 | 0.0000 |
| heavy_tail | t5 | 500.0000 | Projection-CvM | 0.7930 | 0.0128 | 0.0000 |
| heavy_tail | t5 | 500.0000 | KSD | 0.9920 | 0.0028 | 0.0000 |
| heavy_tail | t5 | 500.0000 | Energy | 0.8900 | 0.0099 | 0.0000 |
| heavy_tail | t5 | 1000.0000 | Beta-tree | 0.8710 | 0.0106 | 0.0000 |
| heavy_tail | t5 | 1000.0000 | Projection-CvM | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t5 | 1000.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t5 | 1000.0000 | Energy | 1.0000 | 0.0000 | 0.0000 |
| heavy_tail | t10 | 250.0000 | Beta-tree | 0.0330 | 0.0056 | 0.0000 |
| heavy_tail | t10 | 250.0000 | Projection-CvM | 0.0560 | 0.0073 | 0.0000 |
| heavy_tail | t10 | 250.0000 | KSD | 0.1620 | 0.0117 | 0.0000 |
| heavy_tail | t10 | 250.0000 | Energy | 0.0610 | 0.0076 | 0.0000 |
| heavy_tail | t10 | 500.0000 | Beta-tree | 0.0670 | 0.0079 | 0.0000 |
| heavy_tail | t10 | 500.0000 | Projection-CvM | 0.0810 | 0.0086 | 0.0000 |
| heavy_tail | t10 | 500.0000 | KSD | 0.2910 | 0.0144 | 0.0000 |
| heavy_tail | t10 | 500.0000 | Energy | 0.1070 | 0.0098 | 0.0000 |
| heavy_tail | t10 | 1000.0000 | Beta-tree | 0.1400 | 0.0110 | 0.0000 |
| heavy_tail | t10 | 1000.0000 | Projection-CvM | 0.1960 | 0.0126 | 0.0000 |
| heavy_tail | t10 | 1000.0000 | KSD | 0.6430 | 0.0152 | 0.0000 |
| heavy_tail | t10 | 1000.0000 | Energy | 0.2800 | 0.0142 | 0.0000 |
| heavy_tail | t30 | 250.0000 | Beta-tree | 0.0360 | 0.0059 | 0.0000 |
| heavy_tail | t30 | 250.0000 | Projection-CvM | 0.0610 | 0.0076 | 0.0000 |
| heavy_tail | t30 | 250.0000 | KSD | 0.0700 | 0.0081 | 0.0000 |
| heavy_tail | t30 | 250.0000 | Energy | 0.0590 | 0.0075 | 0.0000 |
| heavy_tail | t30 | 500.0000 | Beta-tree | 0.0450 | 0.0066 | 0.0000 |
| heavy_tail | t30 | 500.0000 | Projection-CvM | 0.0450 | 0.0066 | 0.0000 |
| heavy_tail | t30 | 500.0000 | KSD | 0.0670 | 0.0079 | 0.0000 |
| heavy_tail | t30 | 500.0000 | Energy | 0.0470 | 0.0067 | 0.0000 |
| heavy_tail | t30 | 1000.0000 | Beta-tree | 0.0410 | 0.0063 | 0.0000 |
| heavy_tail | t30 | 1000.0000 | Projection-CvM | 0.0420 | 0.0063 | 0.0000 |
| heavy_tail | t30 | 1000.0000 | KSD | 0.0700 | 0.0081 | 0.0000 |
| heavy_tail | t30 | 1000.0000 | Energy | 0.0460 | 0.0066 | 0.0000 |
| location | 0.10 | 250.0000 | Beta-tree | 0.1090 | 0.0099 | 0.0000 |
| location | 0.10 | 250.0000 | Projection-CvM | 0.2550 | 0.0138 | 0.0000 |
| location | 0.10 | 250.0000 | KSD | 0.2310 | 0.0133 | 0.0000 |
| location | 0.10 | 250.0000 | Energy | 0.2530 | 0.0137 | 0.0000 |
| location | 0.10 | 500.0000 | Beta-tree | 0.2190 | 0.0131 | 0.0000 |
| location | 0.10 | 500.0000 | Projection-CvM | 0.4610 | 0.0158 | 0.0000 |
| location | 0.10 | 500.0000 | KSD | 0.4280 | 0.0156 | 0.0000 |
| location | 0.10 | 500.0000 | Energy | 0.4670 | 0.0158 | 0.0000 |
| location | 0.10 | 1000.0000 | Beta-tree | 0.4050 | 0.0155 | 0.0000 |
| location | 0.10 | 1000.0000 | Projection-CvM | 0.7840 | 0.0130 | 0.0000 |
| location | 0.10 | 1000.0000 | KSD | 0.7480 | 0.0137 | 0.0000 |
| location | 0.10 | 1000.0000 | Energy | 0.8010 | 0.0126 | 0.0000 |
| location | 0.20 | 250.0000 | Beta-tree | 0.4810 | 0.0158 | 0.0000 |
| location | 0.20 | 250.0000 | Projection-CvM | 0.7830 | 0.0130 | 0.0000 |
| location | 0.20 | 250.0000 | KSD | 0.7420 | 0.0138 | 0.0000 |
| location | 0.20 | 250.0000 | Energy | 0.7880 | 0.0129 | 0.0000 |
| location | 0.20 | 500.0000 | Beta-tree | 0.8350 | 0.0117 | 0.0000 |
| location | 0.20 | 500.0000 | Projection-CvM | 0.9750 | 0.0049 | 0.0000 |
| location | 0.20 | 500.0000 | KSD | 0.9640 | 0.0059 | 0.0000 |
| location | 0.20 | 500.0000 | Energy | 0.9790 | 0.0045 | 0.0000 |
| location | 0.20 | 1000.0000 | Beta-tree | 0.9910 | 0.0030 | 0.0000 |
| location | 0.20 | 1000.0000 | Projection-CvM | 1.0000 | 0.0000 | 0.0000 |
| location | 0.20 | 1000.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| location | 0.20 | 1000.0000 | Energy | 1.0000 | 0.0000 | 0.0000 |
| location | 0.30 | 250.0000 | Beta-tree | 0.8780 | 0.0103 | 0.0000 |
| location | 0.30 | 250.0000 | Projection-CvM | 0.9920 | 0.0028 | 0.0000 |
| location | 0.30 | 250.0000 | KSD | 0.9840 | 0.0040 | 0.0000 |
| location | 0.30 | 250.0000 | Energy | 0.9910 | 0.0030 | 0.0000 |
| location | 0.30 | 500.0000 | Beta-tree | 1.0000 | 0.0000 | 0.0000 |
| location | 0.30 | 500.0000 | Projection-CvM | 1.0000 | 0.0000 | 0.0000 |
| location | 0.30 | 500.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| location | 0.30 | 500.0000 | Energy | 1.0000 | 0.0000 | 0.0000 |
| location | 0.30 | 1000.0000 | Beta-tree | 1.0000 | 0.0000 | 0.0000 |
| location | 0.30 | 1000.0000 | Projection-CvM | 1.0000 | 0.0000 | 0.0000 |
| location | 0.30 | 1000.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| location | 0.30 | 1000.0000 | Energy | 1.0000 | 0.0000 | 0.0000 |
| location | 0.40 | 250.0000 | Beta-tree | 0.9930 | 0.0026 | 0.0000 |
| location | 0.40 | 250.0000 | Projection-CvM | 0.9990 | 0.0010 | 0.0000 |
| location | 0.40 | 250.0000 | KSD | 0.9990 | 0.0010 | 0.0000 |
| location | 0.40 | 250.0000 | Energy | 0.9990 | 0.0010 | 0.0000 |
| location | 0.40 | 500.0000 | Beta-tree | 1.0000 | 0.0000 | 0.0000 |
| location | 0.40 | 500.0000 | Projection-CvM | 1.0000 | 0.0000 | 0.0000 |
| location | 0.40 | 500.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| location | 0.40 | 500.0000 | Energy | 1.0000 | 0.0000 | 0.0000 |
| location | 0.40 | 1000.0000 | Beta-tree | 1.0000 | 0.0000 | 0.0000 |
| location | 0.40 | 1000.0000 | Projection-CvM | 1.0000 | 0.0000 | 0.0000 |
| location | 0.40 | 1000.0000 | KSD | 1.0000 | 0.0000 | 0.0000 |
| location | 0.40 | 1000.0000 | Energy | 1.0000 | 0.0000 | 0.0000 |
| multimodality | 0.25 | 250.0000 | Beta-tree | 0.0370 | 0.0060 | 0.0000 |
| multimodality | 0.25 | 250.0000 | Projection-CvM | 0.0560 | 0.0073 | 0.0000 |
| multimodality | 0.25 | 250.0000 | KSD | 0.0610 | 0.0076 | 0.0000 |
| multimodality | 0.25 | 250.0000 | Energy | 0.0520 | 0.0070 | 0.0000 |
| multimodality | 0.25 | 500.0000 | Beta-tree | 0.0370 | 0.0060 | 0.0000 |
| multimodality | 0.25 | 500.0000 | Projection-CvM | 0.0430 | 0.0064 | 0.0000 |
| multimodality | 0.25 | 500.0000 | KSD | 0.0520 | 0.0070 | 0.0000 |
| multimodality | 0.25 | 500.0000 | Energy | 0.0510 | 0.0070 | 0.0000 |
| multimodality | 0.25 | 1000.0000 | Beta-tree | 0.0420 | 0.0063 | 0.0000 |
| multimodality | 0.25 | 1000.0000 | Projection-CvM | 0.0470 | 0.0067 | 0.0000 |
| multimodality | 0.25 | 1000.0000 | KSD | 0.0470 | 0.0067 | 0.0000 |
| multimodality | 0.25 | 1000.0000 | Energy | 0.0530 | 0.0071 | 0.0000 |
| multimodality | 0.50 | 250.0000 | Beta-tree | 0.0400 | 0.0062 | 0.0000 |
| multimodality | 0.50 | 250.0000 | Projection-CvM | 0.0590 | 0.0075 | 0.0000 |
| multimodality | 0.50 | 250.0000 | KSD | 0.0620 | 0.0076 | 0.0000 |
| multimodality | 0.50 | 250.0000 | Energy | 0.0570 | 0.0073 | 0.0000 |
| multimodality | 0.50 | 500.0000 | Beta-tree | 0.0330 | 0.0056 | 0.0000 |
| multimodality | 0.50 | 500.0000 | Projection-CvM | 0.0470 | 0.0067 | 0.0000 |
| multimodality | 0.50 | 500.0000 | KSD | 0.0460 | 0.0066 | 0.0000 |
| multimodality | 0.50 | 500.0000 | Energy | 0.0500 | 0.0069 | 0.0000 |
| multimodality | 0.50 | 1000.0000 | Beta-tree | 0.0410 | 0.0063 | 0.0000 |
| multimodality | 0.50 | 1000.0000 | Projection-CvM | 0.0440 | 0.0065 | 0.0000 |
| multimodality | 0.50 | 1000.0000 | KSD | 0.0520 | 0.0070 | 0.0000 |
| multimodality | 0.50 | 1000.0000 | Energy | 0.0460 | 0.0066 | 0.0000 |
| multimodality | 0.70 | 250.0000 | Beta-tree | 0.0550 | 0.0072 | 0.0000 |
| multimodality | 0.70 | 250.0000 | Projection-CvM | 0.0560 | 0.0073 | 0.0000 |
| multimodality | 0.70 | 250.0000 | KSD | 0.0530 | 0.0071 | 0.0000 |
| multimodality | 0.70 | 250.0000 | Energy | 0.0520 | 0.0070 | 0.0000 |
| multimodality | 0.70 | 500.0000 | Beta-tree | 0.0770 | 0.0084 | 0.0000 |
| multimodality | 0.70 | 500.0000 | Projection-CvM | 0.0490 | 0.0068 | 0.0000 |
| multimodality | 0.70 | 500.0000 | KSD | 0.0660 | 0.0079 | 0.0000 |
| multimodality | 0.70 | 500.0000 | Energy | 0.0550 | 0.0072 | 0.0000 |
| multimodality | 0.70 | 1000.0000 | Beta-tree | 0.1470 | 0.0112 | 0.0000 |
| multimodality | 0.70 | 1000.0000 | Projection-CvM | 0.0790 | 0.0085 | 0.0000 |
| multimodality | 0.70 | 1000.0000 | KSD | 0.1120 | 0.0100 | 0.0000 |
| multimodality | 0.70 | 1000.0000 | Energy | 0.0850 | 0.0088 | 0.0000 |
| multimodality | 0.85 | 250.0000 | Beta-tree | 0.3370 | 0.0149 | 0.0000 |
| multimodality | 0.85 | 250.0000 | Projection-CvM | 0.1850 | 0.0123 | 0.0000 |
| multimodality | 0.85 | 250.0000 | KSD | 0.1570 | 0.0115 | 0.0000 |
| multimodality | 0.85 | 250.0000 | Energy | 0.1930 | 0.0125 | 0.0000 |
| multimodality | 0.85 | 500.0000 | Beta-tree | 0.6800 | 0.0148 | 0.0000 |
| multimodality | 0.85 | 500.0000 | Projection-CvM | 0.4670 | 0.0158 | 0.0000 |
| multimodality | 0.85 | 500.0000 | KSD | 0.3600 | 0.0152 | 0.0000 |
| multimodality | 0.85 | 500.0000 | Energy | 0.5230 | 0.0158 | 0.0000 |
| multimodality | 0.85 | 1000.0000 | Beta-tree | 0.9740 | 0.0050 | 0.0000 |
| multimodality | 0.85 | 1000.0000 | Projection-CvM | 0.9760 | 0.0048 | 0.0000 |
| multimodality | 0.85 | 1000.0000 | KSD | 0.8860 | 0.0101 | 0.0000 |
| multimodality | 0.85 | 1000.0000 | Energy | 0.9900 | 0.0031 | 0.0000 |

## Runtime

| method | n | observations | mean_runtime_seconds | median_runtime_seconds |
| --- | --- | --- | --- | --- |
| Beta-tree | 250.0000 | 1000.0000 | 0.0016 | 0.0000 |
| Projection-CvM | 250.0000 | 1000.0000 | 0.0295 | 0.0300 |
| KSD | 250.0000 | 1000.0000 | 0.4011 | 0.4100 |
| Energy | 250.0000 | 1000.0000 | 0.0033 | 0.0000 |
| Beta-tree | 500.0000 | 1000.0000 | 0.0062 | 0.0000 |
| Projection-CvM | 500.0000 | 1000.0000 | 0.1158 | 0.0900 |
| KSD | 500.0000 | 1000.0000 | 3.3355 | 2.5600 |
| Energy | 500.0000 | 1000.0000 | 0.0258 | 0.0200 |
| Beta-tree | 1000.0000 | 1000.0000 | 0.0112 | 0.0100 |
| Projection-CvM | 1000.0000 | 1000.0000 | 0.1536 | 0.1100 |
| KSD | 1000.0000 | 1000.0000 | 9.2222 | 7.7700 |
| Energy | 1000.0000 | 1000.0000 | 0.0419 | 0.0300 |

A full 17 x 3 x 1000 run is estimated at 52.04 CPU-hours and approximately 8.67 wall-hours with 6 workers, based on null median method runtimes.

## Validation

Run: final_B1000
Raw rows: 408000
Expected replicates per configuration: 1000
Failures recorded: 0
PASS: all paired-design and output checks passed.
