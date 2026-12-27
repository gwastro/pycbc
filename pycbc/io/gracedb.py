"""
Class and function for use in dealing with GraceDB uploads
"""

import copy
import json
import logging
import os
import re
from multiprocessing.dummy import threading

import certifi
import lal
import numpy
from igwn_ligolw import ligolw, lsctables
from igwn_ligolw import utils as ligolw_utils

import pycbc
from pycbc import constants, pnutils
from pycbc import version as pycbc_version
from pycbc.io.ligolw import (
    create_process_table,
    make_psd_xmldoc,
    return_empty_sngl,
    snr_series_to_xml,
)
from pycbc.mchirp_area import calc_probabilities
from pycbc.results import generate_asd_plot, generate_snr_plot, source_color

logger = logging.getLogger(__name__)


def _single_value(value):
    """Return a Python scalar from scalar or single-element array input."""
    return numpy.asarray(value).item()


def insert_gracedb_option_group(parser):
    """Adds command-line options to configure access to a GraceDB server."""
    gracedb_group = parser.add_argument_group(
        "Options determining the upload of events to gracedb"
    )

    gracedb_group.add_argument(
        "--bootstrap-servers",
        help="The bootstrap server passed into the GraceDB Kafka producer class",
    )


class CandidateForGraceDB:
    """This class provides an interface for uploading candidates to GraceDB."""

    def __init__(self, coinc_ifos, ifos, coinc_results, **kwargs):
        """
        Initialize a representation of a zerolag candidate for upload to
        GraceDB.

        Parameters
        ----------
        coinc_ifos: list of strs
            A list of the originally triggered ifos with SNR above threshold
            for this candidate, before possible significance followups.
        ifos: list of strs
            A list of ifos which may have triggers identified in coinc_results
            for this candidate: ifos potentially contributing to significance
        coinc_results: dict of values
            A dictionary of values. The format is defined in
            `pycbc/events/coinc.py` and matches the on-disk representation in
            the hdf file for this time.
        psds: dict of FrequencySeries
            Dictionary providing PSD estimates for all detectors observing.
        low_frequency_cutoff: float
            Minimum valid frequency for the PSD estimates.
        high_frequency_cutoff: float, optional
            Maximum frequency considered for the PSD estimates. Default None.
        skyloc_data: dict of dicts, optional
            Dictionary providing SNR time series for each detector, to be used
            in sky localization with BAYESTAR. The format should be
            `skyloc_data['H1']['snr_series']`. More detectors can be present
            than in `ifos`; if so, extra detectors will only be used for sky
            localization.
        channel_names: dict of strings, optional
            Strain channel names for each detector. Will be recorded in the
            `sngl_inspiral` table.
        padata: PAstroData instance
            Organizes info relevant to the astrophysical probability of the
            candidate.
        mc_area_args: dict of dicts, optional
            Dictionary providing arguments to be used in source probability
            estimation with `pycbc/mchirp_area.py`.

        """
        self.coinc_results = coinc_results
        self.psds = kwargs["psds"]
        self.basename = None
        if kwargs.get("gracedb"):
            self.gracedb = kwargs["gracedb"]
        if kwargs.get("producer"):
            self.producer = kwargs["producer"]

        # Determine if the candidate should be marked as HWINJ
        self.is_hardware_injection = "HWINJ" in coinc_results and coinc_results["HWINJ"]

        # We may need to apply a time offset for premerger search
        self.time_offset = 0
        rtoff = f"foreground/{ifos[0]}/time_offset"
        if rtoff in coinc_results:
            self.time_offset = coinc_results[rtoff]

        # Check for ifos with SNR peaks in coinc_results
        self.et_ifos = [i for i in ifos if f"foreground/{i}/end_time" in coinc_results]

        if "skyloc_data" in kwargs:
            sld = kwargs["skyloc_data"]
            assert len({sld[ifo]["snr_series"].delta_t for ifo in sld}) == 1, (
                "delta_t for all ifos do not match"
            )
            snr_ifos = sld.keys()  # Ifos with SNR time series calculated
            self.snr_series = {ifo: sld[ifo]["snr_series"] for ifo in snr_ifos}
            # Extra ifos have SNR time series but not sngl inspiral triggers

            for ifo in snr_ifos:
                # Ifos used for sky loc must have a PSD
                assert ifo in self.psds
                self.snr_series[ifo].start_time += self.time_offset
        else:
            self.snr_series = None
            snr_ifos = self.et_ifos

        # Set up the bare structure of the xml document
        outdoc = ligolw.Document()
        outdoc.appendChild(ligolw.LIGO_LW())

        proc_id = create_process_table(
            outdoc, program_name="pycbc", detectors=snr_ifos
        ).process_id

        # Set up coinc_definer table
        coinc_def_table = lsctables.CoincDefTable.new()
        coinc_def_id = lsctables.CoincDefID(0)
        coinc_def_row = lsctables.CoincDef()
        coinc_def_row.search = "inspiral"
        coinc_def_row.description = "sngl_inspiral<-->sngl_inspiral coincs"
        coinc_def_row.coinc_def_id = coinc_def_id
        coinc_def_row.search_coinc_type = 0
        coinc_def_table.append(coinc_def_row)
        outdoc.childNodes[0].appendChild(coinc_def_table)

        # Set up coinc inspiral and coinc event tables
        coinc_id = lsctables.CoincID(0)
        coinc_event_table = lsctables.CoincTable.new()
        coinc_event_row = lsctables.Coinc()
        coinc_event_row.coinc_def_id = coinc_def_id
        coinc_event_row.nevents = len(snr_ifos)
        coinc_event_row.instruments = ",".join(snr_ifos)
        coinc_event_row.time_slide_id = lsctables.TimeSlideID(0)
        coinc_event_row.process_id = proc_id
        coinc_event_row.coinc_event_id = coinc_id
        if "foreground/stat" in coinc_results:
            coinc_event_row.likelihood = _single_value(coinc_results["foreground/stat"])
        else:
            coinc_event_row.likelihood = 0.0
        coinc_event_table.append(coinc_event_row)
        outdoc.childNodes[0].appendChild(coinc_event_table)

        # Set up sngls
        sngl_inspiral_table = lsctables.SnglInspiralTable.new()
        coinc_event_map_table = lsctables.CoincMapTable.new()

        # Marker variable recording template info from a valid sngl trigger
        sngl_populated = None
        network_snrsq = 0
        for sngl_id, ifo in enumerate(snr_ifos):
            sngl = return_empty_sngl(nones=True)
            sngl.event_id = lsctables.SnglInspiralID(sngl_id)
            sngl.process_id = proc_id
            sngl.ifo = ifo
            names = [
                n.split("/")[-1] for n in coinc_results if f"foreground/{ifo}" in n
            ]
            for name in names:
                val = coinc_results[f"foreground/{ifo}/{name}"]
                if name == "end_time":
                    val += self.time_offset
                    sngl.end = lal.LIGOTimeGPS(val)
                else:
                    # Sngl inspirals have a restricted set of attributes
                    try:
                        setattr(sngl, name, val)
                    except AttributeError:
                        pass
            if sngl.mass1 and sngl.mass2:
                sngl.mtotal, sngl.eta = pnutils.mass1_mass2_to_mtotal_eta(
                    sngl.mass1, sngl.mass2
                )
                sngl.mchirp, _ = pnutils.mass1_mass2_to_mchirp_eta(
                    sngl.mass1, sngl.mass2
                )
                sngl_populated = sngl
            if sngl.snr:
                sngl.eff_distance = sngl.sigmasq**0.5 / sngl.snr
                network_snrsq += sngl.snr**2.0
            if "channel_names" in kwargs and ifo in kwargs["channel_names"]:
                sngl.channel = kwargs["channel_names"][ifo]
            sngl_inspiral_table.append(sngl)

            # Set up coinc_map entry
            coinc_map_row = lsctables.CoincMap()
            coinc_map_row.table_name = "sngl_inspiral"
            coinc_map_row.coinc_event_id = coinc_id
            coinc_map_row.event_id = sngl.event_id
            coinc_event_map_table.append(coinc_map_row)

            if self.snr_series is not None:
                snr_series_to_xml(self.snr_series[ifo], outdoc, sngl.event_id)

        # Set merger time to the mean of trigger peaks over coinc_results ifos
        self.merger_time = (
            numpy.mean(
                [coinc_results[f"foreground/{ifo}/end_time"] for ifo in self.et_ifos]
            )
            + self.time_offset
        )

        outdoc.childNodes[0].appendChild(coinc_event_map_table)
        outdoc.childNodes[0].appendChild(sngl_inspiral_table)

        # Set up the coinc inspiral table
        coinc_inspiral_table = lsctables.CoincInspiralTable.new()
        coinc_inspiral_row = lsctables.CoincInspiral()
        # This seems to be used as FAP, which should not be in gracedb
        coinc_inspiral_row.false_alarm_rate = 0.0
        coinc_inspiral_row.minimum_duration = 0.0
        coinc_inspiral_row.instruments = tuple(snr_ifos)
        coinc_inspiral_row.coinc_event_id = coinc_id
        coinc_inspiral_row.mchirp = sngl_populated.mchirp
        coinc_inspiral_row.mass = sngl_populated.mtotal
        coinc_inspiral_row.end_time = sngl_populated.end_time
        coinc_inspiral_row.end_time_ns = sngl_populated.end_time_ns
        coinc_inspiral_row.snr = network_snrsq**0.5
        far = 1.0 / (constants.YRJUL_SI * coinc_results["foreground/ifar"])
        coinc_inspiral_row.combined_far = far
        coinc_inspiral_table.append(coinc_inspiral_row)
        outdoc.childNodes[0].appendChild(coinc_inspiral_table)

        # Append the PSDs
        psds_lal = {}
        for ifo, psd in self.psds.items():
            kmin = int(kwargs["low_frequency_cutoff"] / psd.delta_f)
            fseries = lal.CreateREAL8FrequencySeries(
                "psd",
                psd.epoch,
                kwargs["low_frequency_cutoff"],
                psd.delta_f,
                lal.StrainUnit**2 / lal.HertzUnit,
                len(psd) - kmin,
            )
            fseries.data.data = (
                psd.numpy()[kmin:].astype(numpy.float64) / pycbc.DYN_RANGE_FAC**2.0
            )
            psds_lal[ifo] = fseries
        make_psd_xmldoc(psds_lal, outdoc)

        # P astro calculation
        if "padata" in kwargs:
            if "p_terr" in kwargs:
                raise RuntimeError(
                    "Both p_astro calculation data and a "
                    "previously calculated p_terr value were provided, this "
                    "doesn't make sense!"
                )
            assert len(coinc_ifos) < 3, f"p_astro can't handle {coinc_ifos} coinc ifos!"
            trigger_data = {
                "mass1": sngl_populated.mass1,
                "mass2": sngl_populated.mass2,
                "spin1z": sngl_populated.spin1z,
                "spin2z": sngl_populated.spin2z,
                "network_snr": network_snrsq**0.5,
                "far": far,
                "triggered": coinc_ifos,
                # Consider all ifos potentially relevant to detection,
                # ignore those that only contribute to sky loc
                "sensitive": self.et_ifos,
            }
            horizons = {i: self.psds[i].dist for i in self.et_ifos}
            self.p_astro, self.p_terr = kwargs["padata"].do_pastro_calc(
                trigger_data, horizons
            )
        elif "p_terr" in kwargs:
            self.p_astro, self.p_terr = 1 - kwargs["p_terr"], kwargs["p_terr"]
        else:
            self.p_astro, self.p_terr = None, None

        # Source probabilities and hasmassgap estimation
        self.probabilities = None
        self.hasmassgap = None
        if "mc_area_args" in kwargs:
            # Detectors used only for sky localization have no SNR in
            # coinc_results, so their sngl rows carry no effective distance.
            # Only the detectors that actually contributed an SNR can inform
            # the distance estimate. At least one such detector always exists,
            # otherwise there would be no candidate to report.
            eff_distances = [
                sngl.eff_distance
                for sngl in sngl_inspiral_table
                if sngl.eff_distance is not None
            ]
            min_eff_distance = min(eff_distances)
            self.probabilities = calc_probabilities(
                coinc_inspiral_row.mchirp,
                coinc_inspiral_row.snr,
                min_eff_distance,
                kwargs["mc_area_args"],
            )
            if "embright_mg_max" in kwargs["mc_area_args"]:
                hasmg_args = copy.deepcopy(kwargs["mc_area_args"])
                hasmg_args["mass_gap"] = True
                hasmg_args["mass_bdary"]["gap_max"] = kwargs["mc_area_args"][
                    "embright_mg_max"
                ]
                self.hasmassgap = calc_probabilities(
                    coinc_inspiral_row.mchirp,
                    coinc_inspiral_row.snr,
                    min_eff_distance,
                    hasmg_args,
                )["Mass Gap"]

        # Combine p astro and source probs
        if self.p_astro is not None and self.probabilities is not None:
            self.astro_probs = {
                cl: pr * self.p_astro for cl, pr in self.probabilities.items()
            }
            self.astro_probs["Terrestrial"] = self.p_terr
        else:
            self.astro_probs = None

        self.outdoc = outdoc
        self.time = sngl_populated.end

    def save(self, fname):
        """
        Write a file representing this candidate in a LIGOLW XML format
        compatible with GraceDB.

        Parameters
        ----------
        fname: str
            Name of file to write to disk.

        """
        kwargs = {}
        if threading.current_thread() is not threading.main_thread():
            # avoid an error due to no ability to do signal handling in threads
            kwargs["trap_signals"] = None
        ligolw_utils.write_filename(self.outdoc, fname, compress="auto", **kwargs)

        save_dir = os.path.dirname(fname)
        # Save EMBright properties info as json
        if self.hasmassgap is not None:
            self.embright_file = os.path.join(save_dir, "pycbc.em_bright.json")
            with open(self.embright_file, "w") as embrightf:
                json.dump({"HasMassGap": self.hasmassgap}, embrightf)
            logger.info("EM Bright file saved as %s", self.embright_file)

        # Save multi-cpt p astro as json
        if self.astro_probs is not None:
            self.multipa_file = os.path.join(save_dir, "pycbc.p_astro.json")
            with open(self.multipa_file, "w") as multipaf:
                json.dump(self.astro_probs, multipaf)
            logger.info("Multi p_astro file saved as %s", self.multipa_file)

        # Save source probabilities in a json file
        if self.probabilities is not None:
            self.prob_file = os.path.join(save_dir, "src_probs.json")
            with open(self.prob_file, "w") as probf:
                json.dump(self.probabilities, probf)
            logger.info("Source probabilities file saved as %s", self.prob_file)
            # Don't save any other files!
            return

        # Save p astro / p terr as json
        if self.p_astro is not None:
            self.pastro_file = os.path.join(save_dir, "pa_pterr.json")
            with open(self.pastro_file, "w") as pastrof:
                json.dump({"p_astro": self.p_astro, "p_terr": self.p_terr}, pastrof)
            logger.info("P_astro file saved as %s", self.pastro_file)

    def upload(
        self,
        fname,
        gracedb_server=None,
        bootstrap_servers=None,
        testing=True,
        extra_strings=None,
        search="AllSky",
        labels=None,
        config_git_hash=None,
        **kwargs,
    ):
        """
        Upload this candidate to GraceDB, and annotate it with a few useful
        plots and comments.

        Parameters
        ----------
        fname: str
            The name to give the xml file associated with this trigger
        gracedb_server: string, optional
            URL to the GraceDB web API service for uploading the event.
            If omitted, the default will be used.
        bootstrap_servers: string, optional
            The bootstap server used to create the GraceDB Kafka producer instance.
        testing: bool
            Switch to determine if the upload should be sent to gracedb as a
            test trigger (True) or a production trigger (False).
        search: str
            String going into the "search" field of the GraceDB event.
        labels: list
            Optional list of labels to tag the new event with.
        config_git_hash: str, optional
            Git commit ID of the configuration used for this analysis. If
            provided, it is added to the GraceDB log with the ``config`` tag.
        kwargs: named keyword arguments
            Extra keyword arguments to be passed to GraceDB upload function.
            Can also overwrite reload_certificate and reload_buffer here.

        """
        from matplotlib import pyplot as plt

        if fname.endswith(".xml.gz"):
            self.basename = fname.replace(".xml.gz", "")
        elif fname.endswith(".xml"):
            self.basename = fname.replace(".xml", "")
        else:
            raise ValueError(
                f"Upload filename must end in .xml or .xml.gz, got {fname}"
            )

        # First make sure the event is saved on disk
        # as GraceDB operations can fail later
        self.save(fname)

        # hardware injections need to be maked with the INJ tag
        if self.is_hardware_injection:
            labels = (labels or []) + ["INJ"]

        # connect to GraceDB if we are not reusing a connection
        if not hasattr(self, "gracedb"):
            logger.info("Connecting to GraceDB")
            gdbargs = {
                "reload_certificate": True,
                "reload_buffer": 300,
                "api_version": "v2",
            }
            if kwargs is not None:
                gdbargs.update(kwargs)
            if gracedb_server:
                gdbargs["service_url"] = gracedb_server
            try:
                from ligo.gracedb.rest import GraceDb

                self.gracedb = GraceDb(**gdbargs)

            except Exception:
                logger.exception("Failed to create GraceDB client")

        if not hasattr(self, "producer") and bootstrap_servers is not None:
            logger.info("Creating Kafka producer...")
            from ligo.gracedb.kafka import GraceDbKafkaProducer

            ca_bundle = certifi.where()
            self.producer = GraceDbKafkaProducer(
                bootstrap_servers=bootstrap_servers,
                service_url=self.gracedb._service_url,
                ca_cert_path=ca_bundle,
            )

        # create GraceDB event
        logger.info("Uploading %s to GraceDB", fname)
        group = "Test" if testing else "CBC"
        gid = None
        try:
            response = self.gracedb.create_event(
                group,
                "pycbc",
                fname,
                search=search,
                labels=labels,
                kafka=self.producer if hasattr(self, "producer") else None,
                http_fallback=True,
            )
            gid = response.json()["graceid"]
            logger.info("Uploaded event %s", gid)
        except Exception:
            logger.exception("Failed to create GraceDB event")

        # Upload em_bright properties JSON
        if self.hasmassgap is not None and gid is not None:
            try:
                self.gracedb.write_log(
                    gid,
                    "EM Bright properties JSON file upload",
                    filename=self.embright_file,
                    tag_name=["em_bright"],
                )
                logger.info("Uploaded em_bright properties for %s", gid)
            except Exception:
                logger.exception(
                    "Failed to upload em_bright properties file for %s", gid
                )

        # Upload multi-cpt p_astro JSON
        if self.astro_probs is not None and gid is not None:
            try:
                self.gracedb.write_log(
                    gid,
                    "Multi-component p_astro JSON file upload",
                    filename=self.multipa_file,
                    tag_name=["p_astro"],
                    label="PASTRO_READY",
                )
                logger.info("Uploaded multi p_astro for %s", gid)
            except Exception:
                logger.exception("Failed to upload multi p_astro file for %s", gid)

        # If there is p_astro but no probabilities, upload p_astro JSON
        if hasattr(self, "pastro_file") and gid is not None:
            try:
                self.gracedb.write_log(
                    gid,
                    "2-component p_astro JSON file upload",
                    filename=self.pastro_file,
                    tag_name=["sig_info"],
                )
                logger.info("Uploaded p_astro for %s", gid)
            except Exception:
                logger.exception("Failed to upload p_astro file for %s", gid)

        # plot the SNR timeseries and noise PSDs
        if self.snr_series is not None:
            snr_series_fname = self.basename + ".hdf"
            snr_series_plot_fname = self.basename + "_snr.png"
            asd_series_plot_fname = self.basename + "_asd.png"

            triggers = {
                ifo: (
                    self.coinc_results[f"foreground/{ifo}/end_time"] + self.time_offset,
                    self.coinc_results[f"foreground/{ifo}/snr"],
                )
                for ifo in self.et_ifos
            }
            ref_time = int(self.merger_time)
            generate_snr_plot(
                self.snr_series, snr_series_plot_fname, triggers, ref_time
            )

            generate_asd_plot(self.psds, asd_series_plot_fname)

            for ifo in sorted(self.snr_series):
                curr_snrs = self.snr_series[ifo]
                curr_snrs.save(snr_series_fname, group=f"{ifo}/snr")

            # Additionally save the PSDs into the snr_series file
            for ifo in sorted(self.psds):
                # Undo dynamic range factor
                curr_psd = self.psds[ifo].astype(numpy.float64)
                curr_psd /= pycbc.DYN_RANGE_FAC**2.0
                curr_psd.save(snr_series_fname, group=f"{ifo}/psd")

        # Upload SNR series in HDF format and plots
        if self.snr_series is not None and gid is not None:
            try:
                self.gracedb.write_log(
                    gid, "SNR timeseries HDF file upload", filename=snr_series_fname
                )
                self.gracedb.write_log(
                    gid,
                    "SNR timeseries plot upload",
                    filename=snr_series_plot_fname,
                    tag_name=["background"],
                    displayName=["SNR timeseries"],
                )
                self.gracedb.write_log(
                    gid,
                    "ASD plot upload",
                    filename=asd_series_plot_fname,
                    tag_name=["psd"],
                    displayName=["ASDs"],
                )
            except Exception:
                logger.exception("Failed to upload SNR timeseries and ASD for %s", gid)

        # If 'self.prob_file' exists, make pie plot and do uploads.
        # The pie plot only shows relative astrophysical source
        # probabilities, not p_astro vs p_terrestrial
        if hasattr(self, "prob_file"):
            self.prob_plotf = self.prob_file.replace(".json", ".png")
            # Don't try to plot zero probabilities
            prob_plot = {k: v for (k, v) in self.probabilities.items() if v != 0.0}
            labels, sizes = zip(*prob_plot.items(), strict=True)
            colors = [source_color(label) for label in labels]
            fig, ax = plt.subplots()
            ax.pie(
                sizes,
                labels=labels,
                colors=colors,
                autopct="%1.1f%%",
                textprops={"fontsize": 15},
            )
            ax.axis("equal")
            fig.savefig(self.prob_plotf)
            plt.close()
            if gid is not None:
                try:
                    self.gracedb.write_log(
                        gid,
                        "Source probabilities JSON file upload",
                        filename=self.prob_file,
                        tag_name=["pe"],
                    )
                    logger.info("Uploaded source probabilities for %s", gid)
                    self.gracedb.write_log(
                        gid,
                        "Source probabilities plot upload",
                        filename=self.prob_plotf,
                        tag_name=["pe"],
                    )
                    logger.info("Uploaded source probabilities pie chart for %s", gid)
                except Exception:
                    logger.exception(
                        "Failed to upload source probability results for %s", gid
                    )

        if gid is not None:
            try:
                # Add code version info
                gracedb_tag_with_version(
                    self.gracedb, gid, config_git_hash=config_git_hash
                )
                # Add any annotations to the event log
                for text in extra_strings or []:
                    self.gracedb.write_log(gid, text, tag_name=["analyst_comments"])
            except Exception:
                logger.exception(
                    "Something failed during annotation of analyst "
                    "comments for event %s on GraceDB.",
                    fname,
                )

        return gid

GIT_HASH_RE = re.compile(r"[0-9a-fA-F]{40}")
def validate_git_hash(value):
    """Validate and normalize a 40-character hexadecimal Git commit ID."""
    if not isinstance(value, str):
        raise TypeError(
            f"Invalid config_git_hash: {value!r} (expected a string)"
        )
    cleaned = value.strip()
    if not GIT_HASH_RE.fullmatch(cleaned):
        raise ValueError(
            f"Invalid config_git_hash: {value!r} (expected 40 hex characters)"
        )
    return cleaned

def gracedb_tag_with_version(gracedb, event_id, config_git_hash=None):
    """Add a GraceDB log entry reporting PyCBC's version,
       install location and config revision."""
    version_str = "Using PyCBC version {}{} at {}"
    version_str = version_str.format(
        pycbc_version.version,
        " (release)" if pycbc_version.release else "",
        os.path.dirname(pycbc.__file__),
    )
    gracedb.write_log(event_id, version_str)
    if config_git_hash:
        gracedb.write_log(
            event_id,
            f"Configuration git commit: {config_git_hash}",
            tag_name=["config"],
        )


__all__ = [
    "CandidateForGraceDB",
    "gracedb_tag_with_version",
]
