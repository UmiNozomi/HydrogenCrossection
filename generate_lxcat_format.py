#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Generate LXCat format hydrogen reaction cross section files (for PIC-MCC simulation)
Version with plotting functionality
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from datetime import datetime

# Constants
S0 = 1e-16  # sigma_0 [cm^2]
ER = 1.361e-2  # Rydberg constant [keV]

class HydrogenCrossSection:
    """Hydrogen cross section calculation class"""
    
    def __init__(self, data_row):
        self.no = int(data_row['No.'])
        self.process = data_row['Process']
        self.emin = float(data_row['Emin'])  # keV
        self.emax = float(data_row['Emax'])  # keV
        self.eq = int(data_row['Eq.'])
        self.n = int(data_row['n'])
        self.eth = float(data_row['Eth'])  # keV
        
        # Read coefficients
        self.a = [self.eth]
        for i in range(1, self.n + 1):
            key = f'a{i}'
            if key in data_row and pd.notna(data_row[key]):
                self.a.append(float(data_row[key]))
            else:
                self.a.append(0.0)
    
    def f1(self, x, c1, c2):
        return S0 * c1 * np.power(x / ER, c2)
    
    def f2(self, x, c1, c2, c3, c4):
        try:
            val = self.f1(x, c1, c2) / (1 + np.power(x / c3, c2 + c4))
            return val
        except:
            return 0.0
    
    def f3(self, x, c1, c2, c3, c4, c5, c6):
        try:
            val = self.f1(x, c1, c2) / (1 + np.power(x / c3, c2 + c4) + np.power(x / c5, c2 + c6))
            return val
        except:
            return 0.0
    
    def f4(self, x, c1, c2, c3, c4, c5, c6, c7, c8):
        try:
            numerator = self.f1(x, c1, c2) * (1 + np.power(x / c3, c4 - c2))
            denominator = 1 + np.power(x / c5, c4 + c6) + np.power(x / c7, c4 + c8)
            return numerator / denominator
        except:
            return 0.0
    
    def calculate_s(self, e1):
        a = self.a
        
        if self.eq == 1:
            return self.f2(e1, a[1], a[2], a[3], a[4])
        elif self.eq == 2:
            return self.f2(e1, a[1], a[2], a[3], a[4]) + a[5] * self.f2(e1/a[6], a[1], a[2], a[3], a[4])
        elif self.eq == 3:
            return self.f2(e1, a[1], a[2], a[3], a[4]) + self.f2(e1, a[5], a[6], a[7], a[8])
        elif self.eq == 4:
            return (self.f2(e1, a[1], a[2], a[3], a[4]) + 
                   self.f2(e1, a[5], a[6], a[7], a[8]) + 
                   a[9] * self.f2(e1/a[10], a[5], a[6], a[7], a[8]))
        elif self.eq == 5:
            return (self.f2(e1, a[1], a[2], a[3], a[4]) + 
                   self.f2(e1, a[5], a[6], a[7], a[8]) + 
                   self.f2(e1, a[9], a[10], a[11], a[12]))
        elif self.eq == 6:
            return self.f3(e1, a[1], a[2], a[3], a[4], a[5], a[6])
        elif self.eq == 7:
            return self.f2(e1, a[1], a[2], a[3], a[4]) + self.f3(e1, a[5], a[2], a[6], a[7], a[8], a[4])
        elif self.eq == 8:
            return self.f2(e1, a[1], a[2], a[3], a[4]) + self.f3(e1, a[5], a[2], a[6], a[7], a[8], a[9])
        elif self.eq == 9:
            return self.f2(e1, a[1], a[2], a[3], a[4]) + self.f3(e1, a[5], a[6], a[7], a[8], a[9], a[4])
        elif self.eq == 10:
            return self.f3(e1, a[1], a[2], a[3], a[4], a[5], a[6]) + a[7] * self.f3(e1/a[8], a[1], a[2], a[3], a[4], a[5], a[6])
        elif self.eq == 11:
            return self.f3(e1, a[1], a[2], a[3], a[4], a[5], a[6]) + self.f2(e1, a[7], a[8], a[9], a[10])
        elif self.eq == 12:
            return (self.f3(e1, a[1], a[2], a[3], a[4], a[5], a[6]) + 
                   self.f2(e1, a[7], a[8], a[9], a[10]) + 
                   a[11] * self.f2(e1/a[12], a[7], a[8], a[9], a[10]))
        elif self.eq == 13:
            return self.f3(e1, a[1], a[2], a[3], a[4], a[5], a[6]) + self.f3(e1, a[7], a[8], a[9], a[10], a[11], a[12])
        elif self.eq == 14:
            return self.f4(e1, a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8])
        else:
            raise ValueError(f"Invalid Eq number: {self.eq}")
    
    def sigma(self, ek_ev):
        """Calculate cross section"""
        ek_kev = ek_ev * 1e-3
        
        if isinstance(ek_kev, np.ndarray):
            result = np.zeros_like(ek_kev, dtype=float)
            for i, ek in enumerate(ek_kev):
                if ek >= self.eth:
                    e1 = ek - self.a[0]
                    if e1 > 0:
                        try:
                            result[i] = self.calculate_s(e1) * 1e-4
                        except:
                            result[i] = 0.0
            return result
        else:
            if ek_kev < self.eth:
                return 0.0
            e1 = ek_kev - self.a[0]
            if e1 <= 0:
                return 0.0
            try:
                return self.calculate_s(e1) * 1e-4
            except:
                return 0.0
    
    def generate_data(self, n_points=200):
        """Generate data points"""
        if self.eth > 0:
            emin_extended = max(self.eth * 0.01, 1e-4)
        else:
            emin_extended = max(self.emin * 0.01, 1e-4)
        
        emax_extended = self.emax * 10.0
        
        log_emin = np.log(emin_extended)
        log_emax = np.log(emax_extended)
        ek_kev = np.exp(np.linspace(log_emin, log_emax, n_points))
        ek_ev = ek_kev * 1e3
        
        sigma = self.sigma(ek_ev)
        return ek_ev, sigma


def get_reaction_type(process_name):
    """Determine reaction type"""
    if 'momentum' in process_name.lower():
        return 'ELASTIC'
    elif 'alpha' in process_name.lower() or 'Lya' in process_name:
        return 'EXCITATION'
    elif 'e' in process_name and '->' in process_name:
        return 'IONIZATION'
    elif 'fast' in process_name.lower():
        return 'IONIZATION'
    else:
        return 'EFFECTIVE'


def plot_by_type(data_by_type, output_dir):
    """Generate plots for each reaction type"""
    figures_dir = output_dir / 'figures'
    figures_dir.mkdir(exist_ok=True)
    
    print(f"\nGenerating plots in {figures_dir}...")
    
    # Configure plotting style
    plt.style.use('default')
    
    for r_type, cs_list in data_by_type.items():
        plt.figure(figsize=(10, 8))
        
        # Plot each reaction
        for cs in cs_list:
            energy, sigma = cs.generate_data(n_points=300)
            
            # Filter non-positive values for log plot
            mask = (sigma > 1e-30)
            if np.any(mask):
                plt.loglog(energy[mask], sigma[mask], label=f"{cs.process} (No.{cs.no})", linewidth=2)
        
        plt.title(f"{r_type} Cross Sections", fontsize=16)
        plt.xlabel("Energy (eV)", fontsize=14)
        plt.ylabel("Cross Section (m$^2$)", fontsize=14)
        plt.grid(True, which="both", ls="-", alpha=0.3)
        plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0.)
        
        # Adjust layout to accommodate legend
        plt.tight_layout()
        
        # Save
        filename = figures_dir / f"{r_type}.png"
        plt.savefig(filename, dpi=300, bbox_inches='tight')
        print(f" Saved {filename.name}")
        plt.close()


def write_lxcat_file(cs, output_file, reaction_type):
    """Write LXCat format file"""
    
    energy, sigma = cs.generate_data(n_points=200)
    
    with open(output_file, 'w', encoding='utf-8') as f:
        # Header
        f.write("LXCat, www.lxcat.net\n")
        f.write(f"Generated on {datetime.now().strftime('%d %B %Y')}. All rights reserved.\n")
        f.write("\n")
        f.write("RECOMMENDED REFERENCE FORMAT\n")
        f.write("- Tabata & Shirai (2000) database, www.lxcat.net, retrieved on ")
        f.write(f"{datetime.now().strftime('%B %d, %Y')}.\n")
        f.write("\n")
        f.write("CROSS SECTION DATA FORMAT\n")
        f.write("In downloaded files, each collision process is defined by a block consisting of\n")
        f.write("1st line: Collision type (ELASTIC, EXCITATION, IONIZATION, etc.)\n")
        f.write("2nd line: Target and product species\n")
        f.write("3rd line: Threshold energy (eV) or mass ratio\n")
        f.write("4th+ lines: Comments and reference information\n")
        f.write("Finally: Table of cross section vs energy\n")
        f.write("\n")
        f.write("="*100 + "\n")
        f.write("DATABASE:         Tabata & Shirai (2000)\n")
        f.write("PERMLINK:         Atomic Data and Nuclear Data Tables 76, 1-25\n")
        f.write("DESCRIPTION:      Analytic cross sections for H+, H2+, H3+, H, H2 collisions with H2\n")
        f.write("CONTACT:          T. Tabata and T. Shirai\n")
        f.write("="*100 + "\n")
        f.write("\n")
        f.write("*"*100 + "\n")
        f.write("\n")
        
        # Reaction Type
        f.write(f"{reaction_type}\n")
        
        # Process
        f.write(f"{cs.process}\n")
        
        # Threshold
        threshold_ev = cs.eth * 1e3  # keV -> eV
        if reaction_type == 'ELASTIC':
            f.write(f" 1.000000e-3\n")
        else:
            f.write(f" {threshold_ev:.6e}\n")
        
        # Comments
        f.write(f"SPECIES: {cs.process.split('->')[0].strip()} -> {cs.process.split('->')[1].strip() if '->' in cs.process else 'products'}\n")
        f.write(f"PROCESS: {cs.process}\n")
        f.write(f"PARAM.:  Reaction No.{cs.no}, Equation type {cs.eq}\n")
        f.write(f"COMMENT: Tabata & Shirai (2000) analytic formula\n")
        f.write(f"         Energy range: {cs.emin*1e3:.3e} - {cs.emax*1e3:.3e} eV\n")
        f.write(f"         Threshold: {threshold_ev:.3e} eV\n")
        f.write(f"UPDATED: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"COLUMNS: Energy (eV) | Cross section (m2)\n")
        f.write("-"*50 + "\n")
        
        # Data
        for e, s in zip(energy, sigma):
            f.write(f" {e:.6e}\t{s:.6e}\n")
        
        f.write("-"*50 + "\n")
        f.write("="*100 + "\n")


def main():
    """Main function"""
    import os
    
    # Switch to script directory
    script_dir = Path(__file__).parent
    os.chdir(script_dir)
    print(f"Work dir: {os.getcwd()}\n")
    
    # Create output dir
    lxcat_dir = Path('lxcat_format')
    lxcat_dir.mkdir(exist_ok=True)
    
    # Read data
    print("Reading cs_tabata.txt...\n")
    df = pd.read_csv('cs_tabata.txt', sep='\t')
    
    # Reaction numbers
    reaction_numbers = [6, 8, 10, 11, 12, 14, 16, 18, 19, 20, 21, 23, 25,
                       30, 31, 33, 36, 38, 43, 44, 46]
    
    # Types
    reaction_types = {
        6: 'IONIZATION',      # H+ + H2 -> fast H
        8: 'EXCITATION',      # H+ + H2 -> H_alpha
        10: 'ELASTIC',        # H+ + H2 -> momentum transfer
        11: 'IONIZATION',     # H2+ + H2 -> H3+ + H
        12: 'IONIZATION',     # H2+ + H2 -> slow H2+
        14: 'IONIZATION',     # H2+ + H2 -> fast H+
        16: 'EXCITATION',     # H2+ + H2 -> H_alpha
        18: 'IONIZATION',     # H3+ + H2 -> fast H+
        19: 'IONIZATION',     # H3+ + H2 -> fast H2+
        20: 'IONIZATION',     # H3+ + H2 -> fast H
        21: 'IONIZATION',     # H3+ + H2 -> fast H2+
        23: 'EXCITATION',     # H3+ + H2 -> H_alpha
        25: 'ELASTIC',        # H3+ + H2 -> momentum transfer
        30: 'IONIZATION',     # H + H2 -> slow H2+
        31: 'IONIZATION',     # H + H2 -> fast H+
        33: 'EXCITATION',     # H + H2 -> H_alpha
        36: 'ELASTIC',        # H + H2 -> momentum transfer
        38: 'IONIZATION',     # H2 + H2 -> fast H2+
        43: 'IONIZATION',     # H2 + H2 -> fast H+
        44: 'EXCITATION',     # H2 + H2 -> H_alpha
        46: 'ELASTIC',        # H2 + H2 -> momentum transfer
    }
    
    # Files list
    reaction_files = []
    data_by_type = {}
    
    print("Generating LXCat files...\n")
    
    for no in reaction_numbers:
        row = df[df['No.'] == no].iloc[0]
        cs = HydrogenCrossSection(row.to_dict())
        reaction_type = reaction_types[no]
        
        # Store for plotting
        if reaction_type not in data_by_type:
            data_by_type[reaction_type] = []
        data_by_type[reaction_type].append(cs)
        
        # Filename
        process_short = cs.process.replace('+', 'p').replace('->', '_to_').replace(' ', '_')
        process_short = process_short.replace('(', '').replace(')', '')
        filename = f"H2_{no:02d}_{reaction_type}.txt"
        
        output_file = lxcat_dir / filename
        write_lxcat_file(cs, output_file, reaction_type)
        
        # Record info
        threshold_ev = cs.eth * 1e3
        reaction_files.append({
            'no': no,
            'process': cs.process,
            'type': reaction_type,
            'threshold': threshold_ev,
            'filename': filename
        })
        
        print(f" [{reaction_type:12s}] No.{no:2d}: {cs.process:<40s} -> {filename}")
    
    print(f"\nGenerating hydrogen.react...")
    
    # Generate react file
    react_file = lxcat_dir / 'hydrogen.react'
    with open(react_file, 'w', encoding='utf-8') as f:
        f.write("# Hydrogen collision reactions for IEC simulation\n")
        f.write("# Based on Tabata & Shirai (2000)\n")
        f.write("# Format: Reactants -> Products\n")
        f.write("#         lxcat threshold_energy data_file\n")
        f.write("\n")
        
        current_projectile = None
        for info in reaction_files:
            # Projectile
            projectile = info['process'].split('+')[0].strip()
            
            if projectile != current_projectile:
                f.write(f"\n# {projectile} collisions\n")
                current_projectile = projectile
            
            # Write reaction
            f.write(f"{info['process']}\n")
            f.write(f"lxcat {info['threshold']:.6e} {info['filename']}\n")
            f.write("\n")
    
    print(f" React file: hydrogen.react\n")
    
    # Generate README
    readme_file = lxcat_dir / 'README.txt'
    with open(readme_file, 'w', encoding='utf-8') as f:
        f.write("="*80 + "\n")
        f.write("LXCat Format Hydrogen Cross Section Data\n")
        f.write("="*80 + "\n\n")
        f.write("Source:\n")
        f.write("  T. Tabata and T. Shirai,\n")
        f.write('  "Analytic Cross Sections for Collisions of H+, H2+, H3+, H, H2, and H-\n')
        f.write('   with Hydrogen Molecules",\n')
        f.write("  Atomic Data and Nuclear Data Tables 76, 1-25 (2000).\n\n")
        
        f.write("Files:\n")
        f.write("  - hydrogen.react: Reaction config\n")
        f.write("  - H2_XX_*.txt: Cross section data\n\n")
        
        f.write("Reactions:\n")
        f.write("-"*80 + "\n")
        f.write(f"{'No.':<5} {'Type':<15} {'Process':<50} {'Thresh(eV)':<12}\n")
        f.write("-"*80 + "\n")
        
        for info in reaction_files:
            f.write(f"{info['no']:<5} {info['type']:<15} {info['process']:<50} {info['threshold']:<12.3e}\n")
            
    print(f" README: README.txt\n")
    
    # Generate plots
    plot_by_type(data_by_type, lxcat_dir)
    
    print("="*80)
    print(f" Done! Generated {len(reaction_numbers)} files")
    print(f" Output: {lxcat_dir}/")
    print("="*80)


if __name__ == '__main__':
    main()
