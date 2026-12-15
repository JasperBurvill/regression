import pybdsim
import numpy
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

class AnalysisClass(pybdsim.RootEventAnalysis.RootEventAnalyser) :
    # Fixed histogram limits (x, y in m; energy in GeV) so binning is identical between runs.
    # Particles outside these limits are not included in the histograms.
    limits = {"ele_x": (-0.30, 0),
              "ele_y": (-1.0e-3, 1.0e-3),
              "ele_e": (0, 46.0),
              "pho_x": (0.165, 0.195),
              "pho_y": (-0.01, 0.01),
              "pho_e": (0.0, 46.0)}

    def __init__(self) :
        super().__init__()

    def init(self):
        self.eleX = []
        self.eleY = []
        self.eleW = []
        self.eleE = []
        self.phoX = []
        self.phoY = []
        self.phoW = []
        self.phoE = []
        self.histograms    = {}

    def process(self) :
        sampler = self.event.GetSampler(b'sep.')
        for i in range(sampler.n):
            if sampler.partID[i] == 11:
                self.eleX.append(sampler.x[i])
                self.eleY.append(sampler.y[i])
                self.eleW.append(sampler.weight[i])
                self.eleE.append(sampler.energy[i]) # Total energy in GeV
            elif sampler.partID[i] == 22:
                self.phoX.append(sampler.x[i])
                self.phoY.append(sampler.y[i])
                self.phoW.append(sampler.weight[i])
                self.phoE.append(sampler.energy[i])

    def terminate(self):
        self.eleX = numpy.array(self.eleX)
        self.eleY = numpy.array(self.eleY)
        self.eleW = numpy.array(self.eleW)
        self.eleE = numpy.array(self.eleE)
        self.phoX = numpy.array(self.phoX)
        self.phoY = numpy.array(self.phoY)
        self.phoW = numpy.array(self.phoW)
        self.phoE = numpy.array(self.phoE)

        ele_xbins = numpy.linspace(*self.limits["ele_x"], 100)
        ele_ybins = numpy.linspace(*self.limits["ele_y"], 100)
        ele_ebins = numpy.linspace(*self.limits["ele_e"], 100)
        pho_xbins = numpy.linspace(*self.limits["pho_x"], 100)
        pho_ybins = numpy.linspace(*self.limits["pho_y"], 100)
        pho_ebins = numpy.linspace(*self.limits["pho_e"], 100)

        ele_xcounts, ele_xedges = numpy.histogram(self.eleX, bins=ele_xbins, weights=self.eleW)
        ele_ycounts, ele_yedges = numpy.histogram(self.eleY, bins=ele_ybins, weights=self.eleW)
        ele_ecounts, ele_eedges = numpy.histogram(self.eleE, bins=ele_ebins, weights=self.eleW)
        pho_xcounts, pho_xedges = numpy.histogram(self.phoX, bins=pho_xbins, weights=self.phoW)
        pho_ycounts, pho_yedges = numpy.histogram(self.phoY, bins=pho_ybins, weights=self.phoW)
        pho_ecounts, pho_eedges = numpy.histogram(self.phoE, bins=pho_ebins, weights=self.phoW)

        self.histograms["electron_xprofile"] = {"type": "histo1d",
                                                "contents": ele_xcounts,
                                                "xedges": ele_xedges,
                                                "xlabel": "X [m]",
                                                "ylabel": "Weighted counts"}

        self.histograms["electron_yprofile"] = {"type": "histo1d",
                                                "contents": ele_ycounts,
                                                "xedges": ele_yedges,
                                                "xlabel": "Y [m]",
                                                "ylabel": "Weighted counts"}

        self.histograms["electron_energy"] = {"type": "histo1d",
                                              "contents": ele_ecounts,
                                              "xedges": ele_eedges,
                                              "xlabel": "E [GeV]",
                                              "ylabel": "Weighted counts"}

        self.histograms["photon_xprofile"] = {"type": "histo1d",
                                              "contents": pho_xcounts,
                                              "xedges": pho_xedges,
                                              "xlabel": "X [m]",
                                              "ylabel": "Weighted counts"}

        self.histograms["photon_yprofile"] = {"type": "histo1d",
                                              "contents": pho_ycounts,
                                              "xedges": pho_yedges,
                                              "xlabel": "Y [m]",
                                              "ylabel": "Weighted counts"}

        self.histograms["photon_energy"] = {"type": "histo1d",
                                            "contents": pho_ecounts,
                                            "xedges": pho_eedges,
                                            "xlabel": "E [GeV]",
                                            "ylabel": "Weighted counts"}

        self.add_persistent_data("histograms",self.histograms)


def analysis(file_name  = None) :
    a = pybdsim.RootEventAnalysis.RootEventAnalysis(file_name)
    ac = AnalysisClass()
    a.analysis(ac)
    return ac

