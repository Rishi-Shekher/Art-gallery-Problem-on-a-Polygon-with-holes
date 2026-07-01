import sys
import matplotlib.pyplot as plt

def plot_gallery():
    lines = sys.stdin.read().splitlines()
    
    triangles = []
    guards = []
    test_case = 1
    mode = None
    
    for line in lines:
        line = line.strip()
        if not line:
            continue
            
        if line == "TRIANGLES":
            mode = "triangles"
            triangles = []
            continue
        elif line.startswith("GUARDS"):
            mode = "guards"
            guards = []
            continue
        elif line == "END":
            fig, ax = plt.subplots(figsize=(10, 10))
            
            for tri in triangles:
                x = [tri[0], tri[2], tri[4], tri[0]]
                y = [tri[1], tri[3], tri[5], tri[1]]
                
                ax.plot(x, y, 'b-', linewidth=0.5, alpha=0.6)
                ax.fill(x, y, 'skyblue', alpha=0.3)
                
            if guards:
                gx, gy = zip(*guards)
                ax.scatter(gx, gy, color='green', s=70, zorder=5, label=f'Guards (k={len(guards)})')
                
            ax.set_aspect('equal')
            ax.set_title(f"Test Case {test_case}: Art Gallery Guard Placement")
            
             
            plt.tight_layout()
            plt.savefig(f"fig_{test_case}.png")
            
            test_case += 1
            mode = None
            continue
        
        if mode == "triangles":
            parts = list(map(float, line.split()))
            if len(parts) == 6:
                triangles.append(parts)
        elif mode == "guards":
            parts = list(map(float, line.split()))
            if len(parts) == 2:
                guards.append(parts)

if __name__ == "__main__":
    plot_gallery()