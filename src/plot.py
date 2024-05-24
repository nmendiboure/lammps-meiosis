import numpy as np
import plotly.graph_objects as go


def plot_polymer(polymer_positions, sizes, r):
    fig = go.Figure()
    u, v = np.mgrid[0:2 * np.pi:100j, 0:np.pi:50j]
    x = r * np.cos(u) * np.sin(v)
    y = r * np.sin(u) * np.sin(v)
    z = r * np.cos(v)

    fig.add_trace(go.Mesh3d(
        x=x.flatten(),
        y=y.flatten(),
        z=z.flatten(),
        color='lightpink',
        opacity=0.1,
        alphahull=0
    ))

    start = 0
    colors = ['red', 'green', 'blue']
    c = -1
    for s, size in enumerate(sizes):
        positions = polymer_positions[start:start + size]
        start += size
        if s % 2 == 0:
            c += 1
        fig.add_trace(go.Scatter3d(
            x=positions[:, 0],
            y=positions[:, 1],
            z=positions[:, 2],
            mode='lines+markers',
            marker=dict(size=4, color=colors[c]),
            line=dict(color=colors[c], width=2)
        ))

    fig.update_layout(
        scene=dict(
            xaxis=dict(nticks=4, range=[-r - 1, r + 1]),
            yaxis=dict(nticks=4, range=[-r - 1, r + 1]),
            zaxis=dict(nticks=4, range=[-r - 1, r + 1]),
            aspectmode='cube'
        ),
        width=1920,
        height=1080,
        margin=dict(r=20, l=10, b=10, t=10)
    )

    fig.show()