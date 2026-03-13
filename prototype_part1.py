


x = [[3], [11, 6, 5], [4, 11, 5], [0], [2, 6, 6], [12, 19, 2, 1],
    [4, 17, 1, 4, 8], [14, 11], [6], [], [15, 11], [10, 2, 1, 16, 15, 7],
    [5], [], [7], [10, 11], [11], [6, 19], [], [5, 17]]

# Question 1

def verify_undirected(adj):
    for i in range(len(adj)):
        for j in adj[i]:
            # If j is a neighbor of i, check if i is a neighbor of j
            if i not in adj[j]:
                print(f"Symmetry failed: Node {i} connects to {j}, but {j} does not connect to {i}.")
                return False
    return True

is_undirected = verify_undirected(x)
print(f"Is the graph undirected? {is_undirected}")

# Question 2

def get_reachable_nodes(adj, start_node):
    visited = {start_node}
    frontier = [start_node]

    while frontier:
        current = frontier.pop(0)
        for neighbor in adj[current]:
            if neighbor not in visited:
                visited.add(neighbor)
                frontier.append(neighbor)
    return visited

# 1. Check reachability from Node 0
reachable_from_0 = get_reachable_nodes(x, 0)
print(f"Nodes reachable from Node 0: {sorted(list(reachable_from_0))}")

# 2. Find a node NOT in that list
all_nodes = set(range(len(x)))
not_connected_to_0 = all_nodes - reachable_from_0
print(f"Nodes NOT connected to Node 0: {sorted(list(not_connected_to_0))}")

# Pick one example pair
if not_connected_to_0:
    example_node = list(not_connected_to_0)[0]
    print(f"\nResult: Pair ({0}, {example_node}) are not connected by a path.")

# Question 3

import numpy as np

def path_distances(adj, i):
    visited = [i]
    frontier = [i]

    # create an array of the correct length
    distances = np.zeros(len(adj))
    # set all nodes to a distance of -1
    distances[:] = -1
    # node i is at a distance 0
    distances[i] = 0
    # d will count the layers
    d = 0
    while len(frontier) > 0:
        d += 1 # increase d by 1 at each iteration
        next = frontier
        frontier = []
        for j in next:
            neighbours = adj[j]
            for k in neighbours:
                if not k in visited:
                    frontier.append(k)
                    visited.append(k)
                    distances[k] = d
    return distances

def find_max_distance_pairs(adj):
    max_d = 0
    max_pairs = []
    num_nodes = len(adj)


    for i in range(num_nodes):
        dists = path_distances(adj, i)
        for j in range(i + 1, num_nodes):

            if dists[j] > max_d:
                max_d = dists[j]
                max_pairs = [(i, j)]
            elif dists[j] == max_d and max_d > 0:
                max_pairs.append((i, j))

    return max_d, max_pairs

max_dist, pairs = find_max_distance_pairs(x)

print(f"Maximum distance: {int(max_dist)}")
print(f"Number of pairs reaching max distance: {len(pairs)},they are:")
for p in pairs:
    print(p)

# Question 4

def get_component_bfs(adj, start_node):

    visited = {start_node}
    frontier = [start_node]

    while frontier:
        current = frontier.pop(0)
        for neighbor in adj[current]:
            if neighbor not in visited:
                visited.add(neighbor)
                frontier.append(neighbor)
    return visited

def find_all_connected_components(adj):
    num_nodes = len(adj)
    unvisited = set(range(num_nodes)) # at first includes all nodes unvisited
    components = []

    # for node not attributed to a component
    while unvisited:
        # randomly pick a node as start node from unvisited nodes
        start_node = next(iter(unvisited))

        # run bfs to find all the nodes connected to. this node
        component = get_component_bfs(adj, start_node)

        # save them as a component
        components.append(sorted(list(component)))

        # remove all nodes in this component from the unvisited nodes
        unvisited -= component

    return components


all_components = find_all_connected_components(x)

print(f"This graph has {len(all_components)} connected componets:")
for i, comp in enumerate(all_components):
    print(f"component {i+1}: {comp}")