#!/bin/bash -v

set -e

# Install PyCBC
#
# --use-feature venv-isolation is required here:
# See https://github.com/pypa/pip/issues/14278
cd /scratch
python3 -m pip install --no-cache-dir --upgrade pip
python3 -m pip install --no-cache-dir --use-feature venv-isolation -r requirements.txt
python3 -m pip install --no-cache-dir --use-feature venv-isolation -r requirements-igwn.txt
python3 -m pip install --no-cache-dir --use-feature venv-isolation -r companion.txt
python3 -m pip install --no-cache-dir --use-feature venv-isolation -r companion-unpackaged.txt
python3 -m pip install --no-cache-dir --use-feature venv-isolation .
cd /

# Copy PyCBC source repository into the image
mkdir -p /opt/pycbc/src
cp -a /scratch /opt/pycbc/src/pycbc

# Copy the lalsuite extra data into the image
chmod a+rw /dev/fuse
mount /cvmfs/config-osg.opensciencegrid.org
mount /cvmfs/software.igwn.org
mkdir -p /opt/pycbc/pycbc-software/share/lal-data
rsync \
	--exclude='SEOBNRv1ROM*' \
	--exclude='SEOBNRv2ROM_DS_HI_v1.0.hdf5' \
	--exclude='NRSur4d2s_FDROM.hdf5' \
	-ravz \
	/cvmfs/software.igwn.org/pycbc/lalsuite-extra/current/share/lalsimulation/ \
	/opt/pycbc/pycbc-software/share/lal-data/
umount /cvmfs/config-osg.opensciencegrid.org
umount /cvmfs/software.igwn.org

# Set ownership and permissions correctly
chown -R 1000:1000 /opt/pycbc/src /opt/pycbc/pycbc-software
chmod -R u=rwX,g=rX,o=rX /opt/pycbc

# Cleanup any leftover stuff cached by dnf
dnf clean all

exit 0
