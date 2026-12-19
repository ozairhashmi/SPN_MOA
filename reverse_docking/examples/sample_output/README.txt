Sample output from a smoke test, not a real result.

Two targets only (1ZFJ IMP dehydrogenase, 3FN5 sortase A), 5 actives,
1 control and 4 background compounds, docked with smina/Vinardo at
exhaustiveness 8. It is here so you can see the shape of every output file and
figure before you run the real panel.

Do not read anything biological into it: with four background compounds the
z-scores are unstable, and with one control whose target is not in the panel
the ranking has no measured accuracy. fig_validation.png is absent for exactly
that reason - the script skips it when no control recovers a target.
