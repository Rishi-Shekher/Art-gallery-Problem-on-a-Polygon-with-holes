import sys
import math
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

def validate_and_visualize(output_text):
    lines = output_text.strip().split('\n')
    
    triangles = []
    guards = []
    math_bound = 0
    
    mode = None
    for line in lines:
        line = line.strip()
        if not line: continue
        
        if line == "TRIANGLES":
            mode = "T"
            continue
        elif line.startswith("GUARDS"):
            mode = "G"
            math_bound = int(line.split()[1])
            continue
        elif line == "END":
            break
            
        if mode == "T":
            parts = list(map(float, line.split()))
            if len(parts) == 6:
                triangles.append([
                    (parts[0], parts[1]),
                    (parts[2], parts[3]),
                    (parts[4], parts[5])
                ])
        elif mode == "G":
            parts = list(map(float, line.split()))
            if len(parts) == 2:
                guards.append((parts[0], parts[1]))

    print(f"\n--- VALIDATION REPORT ---")
    print(f"Total Triangles Generated: {len(triangles)}")
    print(f"Guards Placed: {len(guards)} (Max Mathematical Bound: {math_bound})")
    
    if len(guards) > math_bound:
        print("❌ FAILED: Guard count exceeds the mathematical bound!")
    else:
        print("✅ PASSED: Guard count is within the mathematical bound.")

    uncovered_triangles = []
    
    def is_guard_on_vertex(vx, vy, guards_list, tol=1e-5):
        for gx, gy in guards_list:
            if math.isclose(vx, gx, abs_tol=tol) and math.isclose(vy, gy, abs_tol=tol):
                return True
        return False

    for t in triangles:
        covered = False
        for vx, vy in t:
            if is_guard_on_vertex(vx, vy, guards):
                covered = True
                break
        if not covered:
            uncovered_triangles.append(t)

    if len(uncovered_triangles) == 0:
        print("✅ PASSED: 100% of triangles are covered by at least one guard.")
        print("          (By convex geometry, the entire polygon is fully monitored!)")
    else:
        print(f"❌ FAILED: {len(uncovered_triangles)} triangles have NO guards on their vertices.")
        print("          These are blind spots caused by the greedy heuristic dropping coverage early.")

    print("\nGenerating visualization plot...")
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.set_aspect('equal')

    for t in triangles:
        poly = Polygon(t, closed=True, edgecolor='blue', facecolor='lightblue', alpha=0.4, linewidth=0.5)
        ax.add_patch(poly)
        
    for t in uncovered_triangles:
        poly = Polygon(t, closed=True, edgecolor='darkred', facecolor='red', alpha=0.8, zorder=3)
        ax.add_patch(poly)

    if guards:
        gx, gy = zip(*guards)
        ax.scatter(gx, gy, color='gold', edgecolor='black', s=100, zorder=5, label='Camera Guards', marker='*')

    ax.autoscale_view()
    plt.title(f"Art Gallery Triangulation & Guard Placement\nGuards: {len(guards)} / {math_bound}")
    plt.legend()
    
    ax.set_xticks([])
    ax.set_yticks([])
    plt.show()

if __name__ == "__main__":
    input_data = sys.stdin.read()
    if not input_data:
        print("Error: No input received. Did you pipe the output from the C program?")
    else:
        validate_and_visualize(input_data)