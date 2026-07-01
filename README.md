# Art Gallery Security Architect: Triangulation and Guard Placement

The core problem involves taking a complex gallery floor plan defined by an outer perimeter and solid internal courtyards or pillars (holes) and partitioning it into simple triangles to calculate the optimal placement of security cameras.

The project solves the classic Art Gallery Problem for Polygons with Holes, implementing geometric primitives and algorithms entirely from scratch without the use of external spatial geometry libraries.

---

## Features

* **Custom Triangulation Engine:** Implements Seidel's randomized incremental algorithm for trapezoidal decomposition, monotone polygon partitioning, and final triangulation in expected O(n log n) time.
* **Complex Geometry Handling:** Successfully processes layouts where multiple internal holes are fully contained within the main polygon boundary, ensuring they do not intersect or overlap.
* **Strict Guard Bound Calculation:** Computes the sharpest known combinatorial upper bound for the number of point guards needed for complete 360-degree visibility. For a polygon with n total vertices and h holes, the theoretical bound implemented is $$\left\lfloor \frac{n + 2h }3 \right\rfloor$$
* **Automated Visualization:** Integrates with matplotlib to generate visual plots of the original gallery floor plan, the triangulated mesh, and the precise (x, y) coordinates of the deployed point guards.

---

## Data Structure Design

To manage the multiply connected polygon and distinguish between solid interiors and void spaces, this implementation utilizes specialized topological structures.

The algorithm uses a Trapezoidal Map (Trap class) combined with randomized segment insertion to break the polygon down. From there, a representation closely mimicking a Doubly-Connected Edge List (DCEL) is used to trace the boundary and hole orientations, allowing the program to cleanly merge hole sequences into the outer boundary without crossing edges.

---



## Usage

The code can be executed via a shell script test.sh or directly using Python. 

**Running the program:**
```bash
python3 main.py < shapes_input.txt
```

---

## Input and Output Format

### Input Format
The program reads from standard input (stdin) in the following exact order:
1. An integer T representing the number of test cases.
2. For each test case, an integer v representing the number of vertices on the outer boundary, followed by v pairs of (x, y) coordinates.
3. An integer h representing the number of internal holes.
4. For each of the h holes, an integer v_i representing the number of vertices for that specific hole, followed by v_i pairs of (x, y) coordinates.

### Output Format
For each test case, the program generates two types of output:
1. **Text Output (Console and output.txt):** A line reading "TRIANGLES" followed by a list of all generated triangles (each defined by 3 pairs of x,y coordinates). This is followed by a line reading "GUARDS k", where k is the maximum point guards required, and then k lines detailing their specific (x, y) locations. The test case ends with the line "END".
2. **Visual Plots:** Image files visualizing the original polygon, the computed triangulation mesh, and the plotted guard placements.

---