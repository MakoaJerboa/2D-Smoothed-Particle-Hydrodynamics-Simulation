import pandas as pd
import matplotlib.pyplot as plt
import argparse
import sys
import numpy as np

def main():
    parser = argparse.ArgumentParser(description='Plot particle data from .dat file')
    parser.add_argument('dat_file', help='Path to the .dat file')
    parser.add_argument('-vx', action='store_true', help='Color by x velocity component')
    parser.add_argument('-vy', action='store_true', help='Color by y velocity component')
    parser.add_argument('-v', action='store_true', help='Color by velocity magnitude')
    parser.add_argument('-d', action='store_true', help='Color by density')
    parser.add_argument('-p', action='store_true', help='Color by pressure')
    
    args = parser.parse_args()
    
    color_options = [args.vx, args.vy, args.v, args.d, args.p]
    if sum(color_options) > 1:
        print("Error: Only one color option can be selected at a time.")
        sys.exit(1)
    
    try:
        df = pd.read_csv(args.dat_file, comment='#', header=None, 
                        names=['x', 'y', 'vx', 'vy', 'rho', 'pressure'], 
                        delim_whitespace=True)
    except FileNotFoundError:
        print(f"Error: File '{args.dat_file}' not found.")
        sys.exit(1)
    except Exception as e:
        print(f"Error reading .dat file: {e}")
        sys.exit(1)
    
    plt.figure(figsize=(10, 8))
    
    if args.vx:
        colors = df['vx']
        color_label = 'X Velocity'
        cmap = 'coolwarm'
    elif args.vy:
        colors = df['vy']
        color_label = 'Y Velocity'
        cmap = 'coolwarm'
    elif args.v:
        colors = np.sqrt(df['vx']**2 + df['vy']**2)
        color_label = 'Velocity Magnitude'
        cmap = 'coolwarm'
    elif args.d:
        colors = df['rho']
        color_label = 'Density'
        cmap = 'coolwarm'
    elif args.p:
        colors = df['pressure']
        color_label = 'Pressure'
        cmap = 'coolwarm'
    else:
        colors = None
        color_label = None
        cmap = None
    
    if colors is not None:
        scatter = plt.scatter(df['x'], df['y'], c=colors, cmap=cmap, s=1, alpha=0.7)
        plt.colorbar(scatter, label=color_label)
    else:
        plt.scatter(df['x'], df['y'], s=1, alpha=0.7, c='black')
    
    plt.xlabel('X Position')
    plt.ylabel('Y Position')
    plt.title('Particle Positions')
    plt.axis('equal')
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    main() 