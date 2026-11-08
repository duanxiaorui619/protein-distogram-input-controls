# Environment self-containment

This package is **not** fully self-contained. The executed clean-room run used
the host Python 3 installation with pre-existing NumPy/Matplotlib (L1 replay and figures) and PyTorch (L2 model
functional checks). LibreOffice Kit was used only for the already-delivered PDFs and was not bundled.
The exact observed versions are in ENVIRONMENT_OBSERVED.json. This is why the final status is PARTIAL_INTEGRATION.
