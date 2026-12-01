R setup for the new HLA Hail/Spark app

This add-on supplies the previously used R installer and checksum-pinned
susieR 0.16.6 archive. It uses the existing, checksum-pinned
susieRobust 0.0.0.9005 archive already in ldl_hla64/insample.
It adds files only; it does not modify model code, configs, or saved fits.

Upload ldl_hla64_R_setup.zip to your home directory (/home/dataproc), then:

cd ~
unzip -o ldl_hla64_R_setup.zip
cd ~/ldl_hla64/insample
bash setup_R.sh 2>&1 | tee setup_R.log

Proceed after the final PASS from check_environment.R. If installation fails,
inspect setup_R.log and install-logs/; no HLA model is launched by this installer.

cd ~/ldl_hla64
bash start_overnight.sh --source-many ../ldl_many_loci10

The default R library is ~/.local/share/aou-ldl-three/R-<Rversion>/library,
matching the HLA workers; AOU_LDL_R_LIBRARY is respected if already set.
Required R dependencies are installed from CRAN if unavailable. A missing
CMake is supplied by a pinned binary wheel in insample/.cmake-tools using
pip --target --no-deps, without replacing managed Python packages. The
private CMake path is used only during setup. No sudo or system upgrades.

Validation: reused the original tested installer; shell/R syntax checked;
local pinned archives' SHA256 verified. Existing-library reuse and final
HLA environment checks tested locally. A fresh Linux dependency compilation
cannot be executed here and remains to be tested in the AoU app.
