# Reproduction levels

| level | status | evidence |
|---|---|---|
| L1 saved-result replay and figures | PASS | clean-room comparison, tolerance 1e-12 |
| L2 model strict loading and functional CPU inference | FUNCTIONAL_PASS_FIDELITY_NOT_ESTABLISHED | 18 weights x 3 forwards = 54; relocation identical=True; saved-example fidelity NOT_ESTABLISHED (max logit diff 6.7e-4) |
| L3 full historical training | NOT_AVAILABLE | historical training/execution chain not recovered |

Seven non-portable features are explicit: 20 GB data volumes external; no bundled Python/NumPy/Matplotlib/PyTorch; no bundled LibreOffice; L2 backend fidelity not established; raw original probability/label alignment unknown; old A1P/A1-F statuses unchanged; author approval/funding/COI NOT_RECORDED.
