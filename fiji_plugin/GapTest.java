import ij.*;
import java.util.*;
import java.nio.file.*;
import javax.swing.*;
public class GapTest {
 static void controls(Glomerulus_Editor g){
  g.target=new JComboBox<>(new String[]{"target"});
  g.other=new JComboBox<>(new String[]{"Automatic"});
  g.status=new JLabel();
 }
 static int count(byte[] a,int t){int n=0;for(byte b:a)if((b&255)==t)n++;return n;}
 public static void main(String[] args)throws Exception{
  int w=56,h=48;
  ImagePlus image=IJ.createImage("Fluorescence","16-bit black",w,h,8);
  ImagePlus mask=IJ.createImage("Labels","8-bit black",w,h,8);
  Glomerulus_Editor g=new Glomerulus_Editor();
  for(int z=1;z<=8;z++)for(int y=0;y<h;y++)for(int x=0;x<w;x++){
   double r=Math.hypot(x-(20+z),y-24);
   image.getStack().getProcessor(z).set(x,y,r<10?3100:r<12?120:1800);
   mask.getStack().getProcessor(z).set(x,y,(z==2||z==6||z==8)&&r<=9?255:x>=26?42:0);
  }
  g.init(image,mask);controls(g);
  g.dir=Files.createTempDirectory("gap-test");g.id="gap";
  ArrayList<Glomerulus_Editor.Gap> gaps=g.gaps(255);
  assert gaps.size()==2&&gaps.get(0).lo==2&&gaps.get(0).hi==6;
  assert g.gaps(42).isEmpty();
  byte[][] original=new byte[9][];
  for(int z=1;z<=8;z++)original[z]=g.plane(z).clone();
  Glomerulus_Editor.Change geometry=g.interpolate(gaps.get(0),255,-1,false);
  Glomerulus_Editor.Change snap=g.interpolate(gaps.get(0),255,-1,true);
  System.out.println("Target pixels before and after refinement "+count(geometry.after,255)+" "+count(snap.after,255));
  assert count(snap.after,255)>count(geometry.after,255);
  for(Glomerulus_Editor.Change c=g.interpolate(gaps.get(0),255,0,true);c!=null;c=c.next){
   assert count(c.before,42)==count(c.after,42);
  }
  for(int z=1;z<=8;z++)assert Arrays.equals(original[z],g.plane(z));
  g.applyGap(snap);
  for(int z=1;z<=8;z++){
   if(z>=3&&z<=5){
    assert count(g.plane(z),42)<count(original[z],42);
    assert (g.plane(z)[24*w+20+z]&255)==255;
   }else assert Arrays.equals(original[z],g.plane(z));
  }
  assert g.gaps(255).size()==1;
  g.history(true);
  for(int z=1;z<=8;z++)assert Arrays.equals(original[z],g.plane(z));
  g.history(false);
  assert g.gaps(255).size()==1;
  try{g.interpolate(gaps.get(0),255,-1,true);throw new AssertionError();}catch(IllegalArgumentException expected){}
  g.applyGap(g.interpolate(gaps.get(1),255,42,true));
  assert g.gaps(255).isEmpty();
  g.saveRevision();
  System.out.println("Gap tests passed"); System.exit(0);
 }
}
