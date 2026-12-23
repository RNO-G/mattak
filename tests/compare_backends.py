import mattak.Dataset
import time
import numpy
import argparse

import gc
import os
import resource


def report_memory(label):
    with open("/proc/self/statm") as memory_file:
        resident_pages = int(memory_file.read().split()[1])

    rss_mib = resident_pages * os.sysconf("SC_PAGE_SIZE") / 1024**2
    peak_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    print(f"[memory] {label}: RSS={rss_mib:.1f} MiB, peak={peak_mib:.1f} MiB",
          flush=True)

def compare_event_info(ev1, ev2):

    if not numpy.all(list(ev1.__dict__.keys()) == list(ev2.__dict__.keys())):
        return False

    for key in ev1.__dict__:
        try:
            if not ev1.__dict__[key] == ev2.__dict__[key]:
                return False
        except ValueError:
            if not numpy.all(ev1.__dict__[key] == ev2.__dict__[key]):
                print(key, ev1.__dict__[key], ev2.__dict__[key])
                return False

    return True


if __name__ == "__main__":
    argparser = argparse.ArgumentParser(description="Test mattak.")
    argparser.add_argument('--station', type=int, default=0)
    argparser.add_argument('--run', type=int, default=0)
    argparser.add_argument('--data_dir', type=str, default=None)
    argparser.add_argument('--voltage_calibration', '-vc', type=str, default=None)
    argparser.add_argument('--calibrate', action="store_true")
    args = argparser.parse_args()

    calibrated = args.calibrate

    report_memory("before dataset construction")
    dset_pyroot = mattak.Dataset.Dataset(
        args.station, args.run, data_path=args.data_dir,
        backend="pyroot", verbose=True, read_daq_status=True,
        voltage_calibration=args.voltage_calibration)
    report_memory("after pyroot dataset construction")

    dset_uproot = mattak.Dataset.Dataset(
        args.station, args.run, data_path=args.data_dir,
        backend="uproot", verbose=True, read_daq_status=True,
        voltage_calibration=args.voltage_calibration)

    report_memory("after uproot dataset construction")
    dset_pyroot.setEntries((0, 100))

    dset_uproot.setEntries((0, 100))

    for name, dset in (("pyroot", dset_pyroot), ("uproot", dset_uproot)):
        report_memory(f"{name}: before repeated reads")

        for iteration in range(10):
            # Reuse identical entries to distinguish initialization from ongoing growth.
            dset.setEntries((0, 100))
            report_memory(f"{name}: read {iteration + 1}, before wfs")

            wfs = dset.wfs(calibrated=calibrated)
            report_memory(f"{name}: read {iteration + 1}, after wfs")
            print(f"  waveform array: {wfs.nbytes / 1024**2:.1f} MiB",
                  flush=True)

            del wfs
            gc.collect()
            report_memory(f"{name}: read {iteration + 1}, after deletion")

    print("Reading pyroot waveforms", flush=True)
    wfs = dset_pyroot.wfs(calibrated=calibrated)
    print(f"pyroot complete: shape={wfs.shape}, bytes={wfs.nbytes}", flush=True)

    print("Reading uproot waveforms", flush=True)
    wfs_uproot = dset_uproot.wfs(calibrated=calibrated)
    print(f"uproot complete: shape={wfs_uproot.shape}, bytes={wfs_uproot.nbytes}", flush=True)

    if calibrated:
        # 0.0001 -> 0.1 mV (1 ADC -> 0.61mV,  0.6 / sqrt(12) -> 1.76)
        # at maximum of 700mV max tolerance is 0.1 mV + 0.001 * 700 mV = 0.17 mV
        # at minmim of -1300mV max tolerance is 0.1mV + 0.001 * 1300 mV = 0.23 mV
        assert numpy.allclose(wfs, wfs_uproot, rtol=0.001, atol=0.0001), "Both backends return different waveforms."
    else:
        assert numpy.all(wfs == wfs_uproot), "Backends return different waveforms."

    print("Waveform comparison complete", flush=True)
    del wfs, wfs_uproot

    eventInfos_pyroot = dset_pyroot.eventInfo()
    eventInfos_uproot = dset_uproot.eventInfo()
    for ev_py, ev_up in zip(eventInfos_pyroot, eventInfos_uproot):
        assert compare_event_info(ev_py, ev_up), "Backends return different event infos"


    dset_pyroot.setEntries((0, 5))
    dset_uproot.setEntries((0, 5))

    wfs_py = []
    wfs_up = []
    for (_, wf_py), (_, wf_up) in zip(dset_pyroot.iterate(), dset_uproot.iterate()):
        assert numpy.all(wf_py == wf_up), "Backends return different waveforms during iterate"
        wfs_py.append(wf_py)
        wfs_up.append(wf_up)

    assert numpy.allclose(wfs_py, wfs_up), "Backends return different waveforms after iterate"
    assert not numpy.allclose(wfs_py[0], wfs_py[1]), "Waveforms returned by pyroot backend are identical"

    # test the `copy` argument of iterate: with copy=False the pyroot backend yields references
    # into ROOT's internal memory which are overwritten with each new event ...
    wfs_py_ref = [wf for _, wf in dset_pyroot.iterate(copy=False)]
    assert numpy.all(wfs_py_ref[0] == wfs_py_ref[1]), \
        "With copy=False the pyroot backend should yield references (identical after iteration)"

    # ... but are correct when consumed immediately
    for (_, wf_ref), wf_copy in zip(dset_pyroot.iterate(copy=False), wfs_py):
        assert numpy.all(wf_ref == wf_copy), \
            "Waveforms from copy=False (consumed immediately) differ from copy=True"

    # the uproot backend ignores copy=False and always yields independent arrays
    wfs_up_ref = [wf for _, wf in dset_uproot.iterate(copy=False)]
    assert not numpy.allclose(wfs_up_ref[0], wfs_up_ref[1]), \
        "Waveforms returned by uproot backend are identical"

    # test the `channels` argument of iterate: the selected channels match those of a full read
    # (in particular, the uproot backend calibrates them with the constants of the right channel)
    channels = [13, 5]
    wfs_sel = {}
    for name, dset in (("pyroot", dset_pyroot), ("uproot", dset_uproot)):
        wfs_full = numpy.array([wf for _, wf in dset.iterate(stop=5, calibrated=calibrated)])
        wfs_sel[name] = numpy.array([wf for _, wf in dset.iterate(stop=5, calibrated=calibrated, channels=channels)])
        assert numpy.all(wfs_sel[name] == wfs_full[:, channels]), \
            f"{name}: iterate(channels=...) differs from the same channels of a full read"

        for chs in (5, numpy.int64(5), (5,)):
            wfs_one = numpy.array([wf for _, wf in dset.iterate(stop=5, calibrated=calibrated, channels=chs)])
            assert numpy.all(wfs_one == wfs_full[:, [5]]), f"{name}: iterate(channels={chs!r}) failed"

        for chs in ([24], [-1], [], [0.5]):
            try:
                next(dset.iterate(stop=5, channels=chs))
            except ValueError:
                pass
            else:
                raise AssertionError(f"{name}: iterate(channels={chs!r}) should raise a ValueError")

        # the selectors are evaluated before reading the waveforms: same result as filtering by hand
        def selector(ev):
            return ev.eventNumber % 2 == 0

        wfs_selected = [(ev.eventNumber, wf) for ev, wf in dset.iterate(
            stop=10, calibrated=calibrated, channels=channels, selectors=selector)]
        wfs_by_hand = [(ev.eventNumber, wf) for ev, wf in dset.iterate(
            stop=10, calibrated=calibrated, channels=channels) if selector(ev)]
        assert len(wfs_selected) and len(wfs_selected) == len(wfs_by_hand), f"{name}: selectors failed"
        for (n1, wf1), (n2, wf2) in zip(wfs_selected, wfs_by_hand):
            assert n1 == n2 and numpy.all(wf1 == wf2), f"{name}: selectors failed"

    if calibrated:
        assert numpy.allclose(wfs_sel["pyroot"], wfs_sel["uproot"], rtol=0.001, atol=0.0001), \
            "Backends return different waveforms for iterate(channels=...)"
    else:
        assert numpy.all(wfs_sel["pyroot"] == wfs_sel["uproot"]), \
            "Backends return different waveforms for iterate(channels=...)"

    print("Successful")
