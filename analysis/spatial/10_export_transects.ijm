// Optional Fiji macro. Open the uncropped tissue_hires_image.png.
// Add straight lines to ROI Manager in proximal-to-distal order.
// Draw each line from the serosal side to the lumen. Save the ROI set separately.
requires("1.54p");
if (nImages == 0) exit("Open the original high-resolution image first.");
n = roiManager("count");
if (n < 2) exit("Add at least two ordered transects to ROI Manager.");
imageLabel = replace(getTitle(), "\"", "\"\"");
out = "image_name,crypt_id,x_base,y_base,x_lumen,y_lumen\n";
for (i=0; i<n; i++) {
    roiManager("select", i);
    if (selectionType() != 5) exit("Expected a straight line at ROI " + (i+1));
    getLine(x1,y1,x2,y2,lineWidth);
    if (x1 == x2 && y1 == y2) exit("Zero length at ROI " + (i+1));
    if (minOf(x1,x2)<0 || minOf(y1,y2)<0 || maxOf(x1,x2)>=getWidth() || maxOf(y1,y2)>=getHeight())
        exit("Check image dimensions at ROI " + (i+1));
    out += "\"" + imageLabel + "\"," + (i+1) + "," + d2s(x1,8) + "," + d2s(y1,8) + "," +
           d2s(x2,8) + "," + d2s(y2,8) + "\n";
}
roiManager("deselect");
dir = getDirectory("Choose output folder");
sample = getString("Sample ID", "WT_698");
path = dir + sample + ".csv";
if (File.exists(path)) exit("Choose a new filename to preserve existing annotations.");
File.saveString(out, path);
print("Saved " + n + " transects to " + path);
