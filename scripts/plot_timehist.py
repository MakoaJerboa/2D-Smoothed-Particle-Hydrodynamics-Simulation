import pandas as pd
import matplotlib.pyplot as plt
import argparse
import sys

def main():
    parser = argparse.ArgumentParser(description='Plot velocity history from CSV file')
    parser.add_argument('csv_file', help='Path to the CSV file')
    
    args = parser.parse_args()
    
    try:
        df = pd.read_csv(args.csv_file, header=None, names=["case", "time", "mean_velocity"])
    except FileNotFoundError:
        print(f"Error: File '{args.csv_file}' not found.")
        sys.exit(1)
    except Exception as e:
        print(f"Error reading CSV file: {e}")
        sys.exit(1)
    
    plt.figure(figsize=(10, 6))
    for case, group in df.groupby("case"):
        plt.plot(group["time"], group["mean_velocity"], label=case)
    
    plt.xlabel("Time")
    plt.ylabel("Mean Velocity")
    plt.title("Sloshing Test: Mean Velocity vs Time")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    main()
