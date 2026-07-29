setBatchMode(true);

arg = getArgument();
p = split(arg, "|");

input_dir  = p[0];
pattern    = p[1];
grid_x     = p[2];
grid_y     = p[3];
output_tif = p[4];
rotate_deg = p[5];

run("Grid/Collection stitching",
"type=[Grid: row-by-row] "
+ "grid_size_x=" + grid_x + " "
+ "grid_size_y=" + grid_y + " "
+ "tile_overlap=20 "
+ "first_file_index_i=1 "
+ "directory=[" + input_dir + "] "
+ "file_names=[" + pattern + "] "
+ "fusion_method=[Max Intensity] "
+ "compute_overlap "
+ "ignore_z_stage "
+ "image_output=[Fuse and display]");

saveAs("Tiff", output_tif);

run("Close All");
setBatchMode(false);