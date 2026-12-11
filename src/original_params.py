"""Container class for a network's parameters (no parameter values).

Code by Joseph A. Kilgore (Kilgore et al., 2026), included unchanged with his permission.
"""
from SimLogger import SimLogger

class Params:
    def __init__(self, groupInfo, connInfo, simTime):
        self.groupInfo = groupInfo
        self.connInfo = connInfo
        self.simTime = simTime
        self.weightedScore = False

    def setFiringRates(self,rates):
        """set base firing rates of neuron types"""
        self.firing_rate = rates

    def setWeighting(self, weightedScore):
        self.weightedScore = weightedScore
        SimLogger.logNotes(f"SETTING WEIGHTED SCORE: {weightedScore}")
        if weightedScore:
            self.connWeighting = {}
            self.groupWeighting = {}
            totalConn = 0
            for (pre,post) in self.connInfo.keys():
                totalConn += int(self.connInfo[(pre,post)]['prob']*self.groupInfo[pre]['pop']*self.groupInfo[post]['pop'])
            for (pre,post) in self.connInfo.keys():
                self.connWeighting[(pre,post)] = int(self.connInfo[(pre,post)]['prob']*self.groupInfo[pre]['pop']*self.groupInfo[post]['pop'])/totalConn
            
            totalNeuron = 0
            for g in self.groupInfo.keys():
                totalNeuron += self.groupInfo[g]['pop']
            for g in self.groupInfo.keys():
                self.groupWeighting[g] = self.groupInfo[g]['pop']/totalNeuron

