# Do disagreements justify a confident choice?

We already know that the two calibrated forecasts disagree most on a subset where neither has a consistent advantage. The [five-pair audit](LINKS.md) gave the richer model an average squared error just over 0.25 on both lists. A constant 50% forecast gives exactly 0.25 on every scored example. We will check two transparent responses to this failure without changing the lists.

* Score a fixed midpoint between the two forecasts. This halves the adjustment to the control. For any outcome the midpoint's squared error equals their average squared error minus a quarter of their squared difference. This is an arithmetic reason to expect some improvement when the competing errors are close. It guarantees no gain over the **better** forecast.
* Compare with a constant 50% forecast. Both models can share an error, so agreement between them would be insufficient evidence of accurate calibration.
* Keep all [selection and score weights](LINKS.md). Use the original rounded forecasts, top five per window for each rule and all scored pairs at least 50 bases apart with equal weight per site pair then per window. Verify rankings and existing scores unchanged. Compare the midpoint with each single forecast and with 50%. Repeat the original resampling and chromosome checks. Show the 50% comparison with each forecast too.
* Report this as a retrospective diagnostic on reused windows. Do not optimize a mixture, replace a forecast, promote an individual pair or introduce a new shortlist based on this result.
