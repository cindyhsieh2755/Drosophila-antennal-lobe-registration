import ij.*;
import java.nio.file.*;
import java.util.Arrays;

public class SaveAsTest {
 public static void main(String[] args)throws Exception{
  Path root=Files.createTempDirectory("save-as-test");
  Path output=Files.createDirectory(root.resolve("My output"));
  Glomerulus_Editor g=new Glomerulus_Editor();
  g.dir=root;g.id="03985";
  ImagePlus m=IJ.createImage("mask","8-bit black",20,20,3);
  for(int z=1;z<=3;z++)Arrays.fill((byte[])m.getStack().getPixels(z),50,80,(byte)25);
  g.init(IJ.createImage("raw","16-bit black",20,20,3),m);
  Path first=g.saveRevision();
  assert first.equals(root.resolve("manual_001"));
  Path saved=g.saveTo(output,"manual_Cindy_v01","03985_corrected");
  assert saved.equals(output.resolve("manual_Cindy_v01"));
  Path label=saved.resolve("labels_03985_corrected.tif");
  byte[] data=Files.readAllBytes(label);
  assert Files.size(saved.resolve("surfaces_03985_corrected.zip"))>0;
  assert Files.size(saved.resolve("centroids_03985_corrected.csv"))>0;
  assert Glomerulus_Editor.sample(label).equals("03985_corrected");
  try{g.saveTo(output,"manual_Cindy_v01","abc");throw new AssertionError();}catch(java.io.IOException expected){}
  assert Arrays.equals(data,Files.readAllBytes(label));
  for(String bad:new String[]{"","..","../outside","a/b","a\\b","CON","A?"}){
   try{g.saveTo(output,bad,"abc");throw new AssertionError();}catch(IllegalArgumentException expected){}
   try{g.saveTo(output,"test",bad);throw new AssertionError();}catch(IllegalArgumentException expected){}
  }
  assert g.saveRevision().equals(root.resolve("manual_002"));
  assert Files.exists(root.resolve("manual_002/labels_03985.tif"));
  System.out.println("Save As, collision protection and automatic numbering passed.");
 }
}
