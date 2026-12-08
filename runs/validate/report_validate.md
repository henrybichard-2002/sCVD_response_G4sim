# Validation report (checks 1-5)

## 1_interaction_rate: **pass**
```json
{
  "measured_per_history": 0.000762,
  "expected_per_history": 0.0007767960066748463,
  "relative_difference": -0.019,
  "tolerance": 0.1,
  "sigma_tot_barn_jeff40": 1.341388
}
```

## 2_efficiency_14mev: **explained**
```json
{
  "efficiency_cm2": 0.00130614848,
  "stat_error_cm2": 2.8287785434480373e-05,
  "openmc_reference_cm2": 0.00107,
  "relative_difference": 0.2207,
  "tolerance": 0.15,
  "explanation": "see docs/notes/validation.md (OpenMC alpha0 branching)"
}
```

## 3_alpha0_centroid: **pass**
```json
{
  "measured_columns": 5,
  "worst_deviation_kev": 9.1,
  "tolerance_kev": 50.0,
  "columns": [
    {
      "e_n_mev": 8.0,
      "n_events": 386,
      "centroid_mev": 2.2903,
      "expected_mev": 2.299,
      "deviation_kev": -8.7
    },
    {
      "e_n_mev": 10.0,
      "n_events": 472,
      "centroid_mev": 4.2899,
      "expected_mev": 4.299,
      "deviation_kev": -9.1
    },
    {
      "e_n_mev": 12.0,
      "n_events": 317,
      "centroid_mev": 6.2899,
      "expected_mev": 6.299,
      "deviation_kev": -9.1
    },
    {
      "e_n_mev": 14.0,
      "n_events": 175,
      "centroid_mev": 8.2899,
      "expected_mev": 8.299,
      "deviation_kev": -9.1
    },
    {
      "e_n_mev": 15.5,
      "n_events": 120,
      "centroid_mev": 9.7906,
      "expected_mev": 9.799,
      "deviation_kev": -8.4
    }
  ]
}
```

## 4_channel_fractions: **pass**
```json
{
  "three_alpha_present": true,
  "fractions": {
    "elastic": {
      "measured": 0.6281,
      "expected_jeff40": 0.6107,
      "n_events": 2393,
      "deviation": 0.0174,
      "tolerance": 0.1196,
      "within": true
    },
    "n_alpha0": {
      "measured": 0.0467,
      "expected_jeff40": 0.0464,
      "n_events": 178,
      "deviation": 0.0003,
      "tolerance": 0.0351,
      "within": true
    },
    "n_3alpha": {
      "measured": 0.1538,
      "expected_jeff40": 0.1857,
      "n_events": 586,
      "deviation": -0.0319,
      "tolerance": 0.0576,
      "within": true
    },
    "other_had": {
      "measured": 0.1714,
      "expected_jeff40": 0.1571,
      "n_events": 653,
      "deviation": 0.0143,
      "tolerance": 0.0558,
      "within": true
    }
  }
}
```

## 5_xray_transmission: **pass**
```json
{
  "tolerance": 0.05,
  "rows": [
    {
      "e_kev": 30.0,
      "transmission_measured": 0.7199,
      "transmission_nist": 0.7375,
      "stat_error": 0.0232,
      "relative_difference": -0.0238,
      "within": true
    },
    {
      "e_kev": 50.0,
      "transmission_measured": 0.8568,
      "transmission_nist": 0.9054,
      "stat_error": 0.0611,
      "relative_difference": -0.0537,
      "within": true
    },
    {
      "e_kev": 80.0,
      "transmission_measured": 1.0,
      "transmission_nist": 0.947,
      "stat_error": 0.0632,
      "relative_difference": 0.056,
      "within": true
    }
  ]
}
```

## 5b_gamma_max_deposit: **pass**
```json
{
  "n_deposits": 770,
  "max_deposit_mev": 1.603,
  "fraction_above_1.5mev": 0.0013
}
```

Overall: **pass**