import React, { useState, useMemo } from 'react';

const NAC_Simulator = () => {
  // Track which lights are currently ON (persistent toggle state)
  const [activeLights, setActiveLights] = useState({});
  const [dnaStrand, setDnaStrand] = useState('');
  const [lastAction, setLastAction] = useState('');

  const wavelengths = [
    { nm: 405, color: '#9945FF', activates: [], deactivates: ['TdT', 'A_binder'], label: '405nm', desc: 'OFF: TdT, A' },
    { nm: 450, color: '#0088FF', activates: ['TdT'], deactivates: [], label: '450nm', desc: 'ON: TdT' },
    { nm: 500, color: '#00DD77', activates: ['A_binder'], deactivates: [], label: '500nm', desc: 'ON: A-binder' },
    { nm: 520, color: '#77EE00', activates: [], deactivates: ['G_binder'], label: '520nm', desc: 'OFF: G-binder' },
    { nm: 580, color: '#FFAA00', activates: ['G_binder'], deactivates: [], label: '580nm', desc: 'ON: G-binder' },
    { nm: 650, color: '#FF5500', activates: [], deactivates: ['T_binder'], label: '650nm', desc: 'OFF: T-binder' },
    { nm: 660, color: '#FF3300', activates: ['C_binder'], deactivates: [], label: '660nm', desc: 'ON: C-binder' },
    { nm: 730, color: '#DD0022', activates: [], deactivates: ['C_binder'], label: '730nm', desc: 'OFF: C-binder' },
    { nm: 750, color: '#AA0044', activates: ['T_binder'], deactivates: [], label: '750nm', desc: 'ON: T-binder' },
  ];

  const components = [
    { id: 'TdT', name: 'optoTdT', protein: 'LOV2', onWl: 450, offWl: 405, nucleotide: null },
    { id: 'A_binder', name: 'A-binder', protein: 'Dronpa', onWl: 500, offWl: 405, nucleotide: 'A' },
    { id: 'G_binder', name: 'G-binder', protein: 'BICYCLE-Red', onWl: 580, offWl: 520, nucleotide: 'G' },
    { id: 'C_binder', name: 'C-binder', protein: 'PhyB', onWl: 660, offWl: 730, nucleotide: 'C' },
    { id: 'T_binder', name: 'T-binder', protein: 'BphP1', onWl: 750, offWl: 650, nucleotide: 'T' },
  ];

  // Calculate component states based on which lights are currently active
  // A component is ON if its ON wavelength is active AND its OFF wavelength is NOT active
  const componentStates = useMemo(() => {
    const states = {};
    components.forEach(comp => {
      const onLightActive = activeLights[comp.onWl] || false;
      const offLightActive = activeLights[comp.offWl] || false;
      // Component is active if ON light is on and OFF light is not on
      states[comp.id] = onLightActive && !offLightActive;
    });
    return states;
  }, [activeLights]);

  // Toggle a wavelength on/off
  const toggleWavelength = (wavelength) => {
    setActiveLights(prev => {
      const newState = { ...prev, [wavelength.nm]: !prev[wavelength.nm] };
      const isNowOn = newState[wavelength.nm];
      setLastAction(`${wavelength.label} ${isNowOn ? 'ON' : 'OFF'}`);
      return newState;
    });
  };

  // Turn off all lights
  const allLightsOff = () => {
    setActiveLights({});
    setLastAction('All lights OFF');
  };

  const getCoincidenceStatus = () => {
    const releasedBinders = components.filter(c => c.nucleotide && componentStates[c.id]);
    const releasedNucs = releasedBinders.map(b => b.nucleotide);
    
    if (!componentStates.TdT) {
      if (releasedNucs.length > 0) {
        return { 
          canIncorporate: false, 
          message: `${releasedNucs.join(', ')} released but TdT OFF`, 
          type: 'warning',
          nucleotide: null 
        };
      }
      return { canIncorporate: false, message: 'System idle - TdT inactive', type: 'idle', nucleotide: null };
    }
    
    if (releasedNucs.length === 0) {
      return { canIncorporate: false, message: 'TdT active, no nucleotide released', type: 'partial', nucleotide: null };
    }
    
    if (releasedNucs.length === 1) {
      return { 
        canIncorporate: true, 
        message: `COINCIDENCE: Ready to add ${releasedNucs[0]}`, 
        type: 'ready',
        nucleotide: releasedNucs[0] 
      };
    }
    
    return { 
      canIncorporate: false, 
      message: `ERROR: Multiple nucleotides (${releasedNucs.join(', ')})`, 
      type: 'error',
      nucleotide: null 
    };
  };

  const status = getCoincidenceStatus();

  const incorporate = () => {
    if (status.canIncorporate && status.nucleotide) {
      setDnaStrand(prev => prev + status.nucleotide);
      setLastAction(`Incorporated ${status.nucleotide}`);
    }
  };

  const resetSystem = () => {
    setActiveLights({});
    setLastAction('System reset');
  };

  const clearStrand = () => {
    setDnaStrand('');
    setLastAction('Strand cleared');
  };

  // Quick add: sets the right lights to add a specific nucleotide
  const quickSequence = (nuc) => {
    const nucToOnWl = { A: 500, T: 750, G: 580, C: 660 };
    // Turn on TdT (450) and the appropriate nucleotide binder, turn off conflicting lights
    setActiveLights({
      450: true,  // TdT ON
      [nucToOnWl[nuc]]: true,  // Nucleotide binder ON
    });
    setTimeout(() => {
      setDnaStrand(prev => prev + nuc);
      setLastAction(`Quick-added ${nuc}`);
    }, 100);
  };

  const statusColors = {
    idle: 'bg-gray-700 border-gray-500',
    partial: 'bg-blue-900 border-blue-400',
    warning: 'bg-yellow-900 border-yellow-500',
    ready: 'bg-green-900 border-green-400',
    error: 'bg-red-900 border-red-500',
  };

  const nucColors = { A: '#ef4444', T: '#3b82f6', G: '#eab308', C: '#22c55e' };

  return (
    <div className="min-h-screen bg-gray-900 text-white p-4">
      <div className="max-w-4xl mx-auto space-y-4">
        <div className="text-center">
          <h1 className="text-2xl font-bold">NAC Optogenetic Simulator</h1>
          <p className="text-gray-400 text-sm">Coincidence Detection DNA Synthesis</p>
        </div>

        {/* Wavelength Toggle Buttons */}
        <div className="bg-gray-800 rounded-lg p-4">
          <div className="flex justify-between items-center mb-2">
            <h2 className="font-semibold">Light Controls (click to toggle)</h2>
            <button
              onClick={allLightsOff}
              className="px-3 py-1 rounded bg-gray-600 hover:bg-gray-500 text-sm"
            >
              All Lights OFF
            </button>
          </div>
          <div className="flex flex-wrap gap-2 justify-center">
            {wavelengths.map(wl => (
              <button
                key={wl.nm}
                onClick={() => toggleWavelength(wl)}
                className="relative px-3 py-2 rounded-lg font-mono text-sm font-bold transition-all border-2 hover:scale-105"
                style={{
                  backgroundColor: activeLights[wl.nm] ? wl.color : '#1f2937',
                  borderColor: wl.color,
                  color: activeLights[wl.nm] ? '#000' : wl.color,
                  boxShadow: activeLights[wl.nm] ? `0 0 15px ${wl.color}` : 'none',
                }}
              >
                <div>{wl.label}</div>
                <div className="text-xs opacity-75">{wl.desc}</div>
              </button>
            ))}
          </div>
        </div>

        {/* Component States */}
        <div className="bg-gray-800 rounded-lg p-4">
          <h2 className="font-semibold mb-2">Component States</h2>
          <div className="grid grid-cols-5 gap-2">
            {components.map(comp => (
              <div
                key={comp.id}
                className={`p-2 rounded-lg border-2 text-center transition-all ${
                  componentStates[comp.id] 
                    ? 'bg-green-900 border-green-400' 
                    : 'bg-gray-700 border-gray-600'
                }`}
              >
                <div className="font-bold text-sm">{comp.name}</div>
                <div className="text-xs text-gray-400">{comp.protein}</div>
                <div className="text-xs">
                  <span className="text-green-400">{comp.onWl}</span>/
                  <span className="text-red-400">{comp.offWl}</span>
                </div>
                {comp.nucleotide ? (
                  <div 
                    className="text-2xl font-bold mt-1"
                    style={{ color: componentStates[comp.id] ? nucColors[comp.nucleotide] : '#6b7280' }}
                  >
                    {comp.nucleotide}
                  </div>
                ) : (
                  <div className={`text-lg mt-1 ${componentStates[comp.id] ? 'text-green-400' : 'text-gray-500'}`}>
                    {componentStates[comp.id] ? '⚡' : '○'}
                  </div>
                )}
              </div>
            ))}
          </div>
        </div>

        {/* Coincidence Detector */}
        <div className={`rounded-lg p-4 border-2 ${statusColors[status.type]}`}>
          <div className="flex items-center justify-between">
            <div>
              <h2 className="font-semibold">Coincidence Detector</h2>
              <p className="text-lg">{status.message}</p>
            </div>
            <button
              onClick={incorporate}
              disabled={!status.canIncorporate}
              className={`px-4 py-2 rounded-lg font-bold transition-all ${
                status.canIncorporate 
                  ? 'bg-green-600 hover:bg-green-500 animate-pulse' 
                  : 'bg-gray-600 opacity-50 cursor-not-allowed'
              }`}
            >
              Add to Strand
            </button>
          </div>
        </div>

        {/* Quick Add */}
        <div className="bg-gray-800 rounded-lg p-4">
          <h2 className="font-semibold mb-2">Quick Add</h2>
          <div className="flex gap-2 justify-center">
            {['A', 'T', 'G', 'C'].map(nuc => (
              <button
                key={nuc}
                onClick={() => quickSequence(nuc)}
                className="w-12 h-12 rounded-lg font-bold text-xl hover:scale-110 transition-all"
                style={{ backgroundColor: nucColors[nuc] }}
              >
                {nuc}
              </button>
            ))}
            <button onClick={resetSystem} className="px-3 rounded-lg bg-gray-600 hover:bg-gray-500 text-sm">
              Reset
            </button>
            <button onClick={clearStrand} className="px-3 rounded-lg bg-gray-600 hover:bg-gray-500 text-sm">
              Clear
            </button>
          </div>
        </div>

        {/* DNA Strand */}
        <div className="bg-gray-800 rounded-lg p-4">
          <h2 className="font-semibold mb-2">Synthesized ssDNA ({dnaStrand.length} bp)</h2>
          <div className="bg-black rounded p-3 font-mono text-xl min-h-12 overflow-x-auto whitespace-nowrap">
            <span className="text-gray-500">5'-</span>
            {dnaStrand.split('').map((nuc, i) => (
              <span key={i} style={{ color: nucColors[nuc] }}>{nuc}</span>
            ))}
            <span className="animate-pulse">|</span>
            <span className="text-gray-500">-3'</span>
          </div>
        </div>

        {/* Last Action */}
        {lastAction && (
          <div className="text-center text-sm text-gray-400">
            Last action: {lastAction}
          </div>
        )}
      </div>
    </div>
  );
};

export default NAC_Simulator;
