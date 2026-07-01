import math
import random

def print_poly(vertices):
    print(len(vertices), end=" ")
    for x, y in vertices:
        # Use formatting to avoid scientific notation on large coordinates
        print(f"{x:.2f} {y:.2f}", end=" ")
    print()

def generate_staircase(steps):
    """ CCW Staircase """
    vertices = [(0, 0), (steps * 2, 0), (steps * 2, steps * 2)]
    # Go down and left in steps
    for i in range(steps - 1, -1, -1):
        vertices.append((i * 2 + 2, i * 2))
        vertices.append((i * 2, i * 2))
    
    print("1") # 1 test case
    print_poly(vertices)
    print("0") # 0 holes

def generate_comb(teeth):
    """ CCW Comb with deep pockets """
    vertices = [(0, 0), (teeth * 3, 0), (teeth * 3, 20)]
    # Go left, creating teeth
    for i in range(teeth - 1, -1, -1):
        vertices.append((i * 3 + 2, 20))   # Right side of tooth
        vertices.append((i * 3 + 2, 2))    # Inner pocket
        vertices.append((i * 3 + 1, 2))    # Inner pocket base
        vertices.append((i * 3 + 1, 20))   # Left side of tooth
    vertices.append((0, 20))
    
    print("1") 
    print_poly(vertices)
    print("0") 

def generate_square_spiral(turns):
    """ CCW Spiral corridor """
    vertices = []
    # Outer wall spiraling in
    for i in range(turns):
        vertices.append((i, i))
        vertices.append((100 - i, i))
        vertices.append((100 - i, 100 - i))
        vertices.append((i + 1, 100 - i))
        
    # Inner wall spiraling back out
    # To make it a closed polygon, we reverse the path slightly shifted
    inner = []
    for i in range(turns - 1, -1, -1):
        inner.append((i + 0.5, 100 - i - 0.5))
        inner.append((100 - i - 0.5, 100 - i - 0.5))
        inner.append((100 - i - 0.5, i + 0.5))
        inner.append((i + 0.5, i + 0.5))
    
    vertices.extend(inner)
    
    print("1")
    print_poly(vertices)
    print("0")

def generate_swiss_cheese(grid_w, grid_h):
    """ Massive box with asymmetric, irregular holes """
    outer = [(0, 0), (grid_w * 10, 0), (grid_w * 10, grid_h * 10), (0, grid_h * 10)]
    
    holes = []
    for x in range(1, grid_w):
        for y in range(1, grid_h):
            # Asymmetry: Skip some holes based on a pseudo-random condition
            if (x * y) % 3 == 0 or (x + y) % 7 == 0:
                continue
            
            # Vary hole shapes (Square or Triangle)
            cx, cy = x * 10, y * 10
            if (x % 2 == 0):
                # CW Square hole
                holes.append([(cx+2, cy+2), (cx+2, cy+8), (cx+8, cy+8), (cx+8, cy+2)])
            else:
                # CW Triangle hole
                holes.append([(cx+5, cy+2), (cx+2, cy+8), (cx+8, cy+8)])

    print("1")
    print_poly(outer)
    print(len(holes))
    for hole in holes:
        print_poly(hole)

if __name__ == "__main__":
    import sys
    # Pick which test to generate based on args, or just generate one of each
    test_type = sys.argv[1] if len(sys.argv) > 1 else "all"
    
    if test_type == "staircase":
        generate_staircase(2500)  # 5,000 vertices
    elif test_type == "comb":
        generate_comb(2000)       # 8,000 vertices
    elif test_type == "spiral":
        generate_spiral(1000)     # 8,000 vertices
    elif test_type == "cheese":
        generate_swiss_cheese(40, 40) # ~1000 holes
    else:
        # Print a batch of 4 testcases
        print("4")
        # Note: We must suppress the "1" inside the functions if batching, 
        # so for batching we'd slightly modify the prints. 
        # For simplicity, just run them individually and pipe them!